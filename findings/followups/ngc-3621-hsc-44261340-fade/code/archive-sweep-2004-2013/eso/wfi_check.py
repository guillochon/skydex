"""WFI raw MEF: build an approximate WCS per chip from the mosaic layout (CRPIX = mosaic offsets, 0.238"/px, N up E left),
refine it with Gaia DR3 (shift search + linear fit), and report where the target falls (chip, x, y, distance to edge).
Writes prep_wfi/<name>_chipN.fits cutout chip (bias-subtracted, with refined WCS) for the chip holding the target. usage: wfi_check.py files"""
import sys, os, warnings, numpy as np, psutil
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import fit_wcs_from_points
from astropy.coordinates import SkyCoord
from astropy.table import Table
from photutils.detection import DAOStarFinder
from photutils.background import Background2D
warnings.filterwarnings("ignore")
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
RA, DEC = 169.553735, -32.828286
os.makedirs("prep_wfi", exist_ok=True)
g = Table.read("gaia_dr3_15arcmin.csv"); g = g[g["phot_g_mean_mag"] < 20.5]
gc = SkyCoord(g["ra"], g["dec"], unit="deg")
S = 0.238/3600
res = []
for f in sys.argv[1:]:
    h = fits.open(f); H0 = h[0].header
    name = os.path.basename(f).split(".fits")[0]
    ra0, dec0 = H0["RA"], H0["DEC"]
    # first pass: header-layout WCS for every chip; locate target
    for e in h[1:]:
        H = e.header
        w = WCS(naxis=2); w.wcs.ctype = ["RA---TAN", "DEC--TAN"]; w.wcs.crval = [ra0, dec0]
        # mosaic pixel M = chip pixel - CRPIX + 1 ; pointing assumed at mosaic centre (4096+gap ~ 4160?) -> approximate
        w.wcs.crpix = [H["CRPIX1"] - 1 + 4120, H["CRPIX2"] - 1 + 4120]
        w.wcs.cd = [[-S, 0], [0, S]]
        e.wcs0 = w
    cands = []
    for e in h[1:]:
        x, y = e.wcs0.all_world2pix(RA, DEC, 0)
        nx, ny = e.header["NAXIS1"], e.header["NAXIS2"]
        dmin = min(x - 48, y, nx - 48 - x, ny - 30 - y)
        cands.append((dmin, e))
    cands = sorted(cands, key=lambda c: -c[0])
    for dmin, e in cands[:2]:
        H = e.header; d = e.data.astype(float); ny, nx = d.shape
        bias = np.median(d[:, nx-45:nx-3]); img = d - bias
        mask = np.zeros_like(img, bool); mask[:, :48] = True; mask[:, nx-48:] = True; mask[ny-30:] = True
        img[mask] = np.nan
        bk = Background2D(img, 64, filter_size=3, coverage_mask=mask, fill_value=0.0)
        sub = np.where(mask, 0, img - bk.background); std = np.nanmedian(bk.background_rms[~mask])
        src = DAOStarFinder(fwhm=4.5, threshold=6*std, sharplo=0.3, sharphi=0.9, roundlo=-0.6, roundhi=0.6)(sub, mask=mask)
        src = src[src["peak"] < 30000]; xy = np.array([src["xcentroid"], src["ycentroid"]]).T
        w0 = e.wcs0
        bestm = (0, 0, 0, None)
        for flip in [(1, 1), (-1, 1), (1, -1), (-1, -1)]:
            w = w0.deepcopy(); w.wcs.cd = [[-S*flip[0], 0], [0, S*flip[1]]]
            gx, gy = w.all_world2pix(gc.ra.deg, gc.dec.deg, 0)
            ins = (gx > -600) & (gx < nx+600) & (gy > -600) & (gy < ny+600)
            px, py = gx[ins], gy[ins]
            ox = (xy[:, 0][:, None] - px[None]).ravel(); oy = (xy[:, 1][:, None] - py[None]).ravel()
            k = (abs(ox) < 600) & (abs(oy) < 600)
            H2, xe, ye = np.histogram2d(ox[k], oy[k], bins=[np.arange(-600, 601, 3), np.arange(-600, 601, 3)])
            i, jj = np.unravel_index(H2.argmax(), H2.shape)
            if H2[i, jj] > bestm[0]: bestm = (H2[i, jj], xe[i] + 1.5, ye[jj] + 1.5, w)
        n, dx, dy, w = bestm
        gx, gy = w.all_world2pix(gc.ra.deg, gc.dec.deg, 0); gx += dx; gy += dy
        dd = np.hypot(xy[:, 0][:, None] - gx[None], xy[:, 1][:, None] - gy[None]); j = dd.argmin(0); ok = dd.min(0) < 4
        for it in range(3):
            w = fit_wcs_from_points(xy[j[ok]].T, gc[ok], projection="TAN")
            px, py = w.all_world2pix(gc.ra.deg, gc.dec.deg, 0)
            dd = np.hypot(xy[:, 0][:, None] - px[None], xy[:, 1][:, None] - py[None]); j = dd.argmin(0); r = dd.min(0); ok = r < 1.5
        rms = 0.238*np.sqrt(np.mean(r[ok]**2))
        tx, ty = w.all_world2pix(RA, DEC, 0)
        edge = min(tx - 48, ty, nx - 48 - tx, ny - 30 - ty) * 0.238
        print(name, H0.get("HIERARCH ESO INS FILT1 NAME"), H0.get("EXPTIME"), e.name, "matches", ok.sum(), "rms %.2f\"" % rms, "target %.1f %.1f edge %.1f\"" % (tx, ty, edge),
              "ON" if edge > 0 else "OFF", "fwhm(px) %.2f" % np.nanmedian(src["fwhm"]) if "fwhm" in src.colnames else "")
        out = fits.PrimaryHDU(img.astype(np.float32)); out.header.update(w.to_header())
        for k in ("EXPTIME", "MJD-OBS", "DATE-OBS", "HIERARCH ESO INS FILT1 NAME", "HIERARCH ESO TEL AMBI FWHM START", "HIERARCH ESO TEL AIRM START"):
            if k in H0: out.header[k] = H0[k]
        out.header["EXTSRC"] = e.name; out.header["NGAIA"] = int(ok.sum()); out.header["ASTRMS"] = rms; out.header["EDGEAS"] = edge
        out.header["TGTX"] = float(tx); out.header["TGTY"] = float(ty)
        out.writeto(f"prep_wfi/{name}_{e.name.split('.')[1]}.fits", overwrite=True)
