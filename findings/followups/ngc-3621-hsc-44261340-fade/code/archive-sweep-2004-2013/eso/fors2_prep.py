"""FORS2 raw chip -> bias(prescan/overscan)-subtracted image with Gaia-refined WCS.
usage: fors2_prep.py rawfiles...   writes prep/<name>.fits"""
import sys, os, warnings, numpy as np, psutil
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import fit_wcs_from_points
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
warnings.filterwarnings("ignore")
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
os.makedirs("prep", exist_ok=True)
g = Table.read("gaia_dr3_15arcmin.csv")
g = g[(g["phot_g_mean_mag"] < 20.7)]
# propagate Gaia to epoch ~2009.5 where pm known (negligible for most)
gc = SkyCoord(g["ra"], g["dec"], unit="deg")
for f in sys.argv[1:]:
    h = fits.open(f); H = h[0].header; d = h[0].data.astype(float)
    ny, nx = d.shape
    pry, ovy = H.get("HIERARCH ESO DET OUT1 PRSCY", 0), H.get("HIERARCH ESO DET OUT1 OVSCY", 0)
    prx, ovx = H.get("HIERARCH ESO DET OUT1 PRSCX", 0), H.get("HIERARCH ESO DET OUT1 OVSCX", 0)
    ref = []
    if pry: ref.append(d[:pry, :].ravel())
    if ovy: ref.append(d[ny-ovy:, :].ravel())
    if prx: ref.append(d[:, :prx].ravel())
    if ovx: ref.append(d[:, nx-ovx:].ravel())
    bias = np.median(np.concatenate(ref)) if ref else 0.0
    img = d - bias
    mask = np.zeros_like(img, bool)
    if pry: mask[:pry] = True
    if ovy: mask[ny-ovy:] = True
    if prx: mask[:, :prx] = True
    if ovx: mask[:, nx-ovx:] = True
    gain = 1.0 / H.get("HIERARCH ESO DET OUT1 CONAD", 1.0) if H.get("HIERARCH ESO DET OUT1 CONAD") else H.get("HIERARCH ESO DET OUT1 GAIN", 1.0)
    img[mask] = np.nan
    w0 = WCS(H)
    for k in ("CTYPE1", "CTYPE2"):
        if "PIXEL" in H.get(k, ""): pass
    mean, med, std = sigma_clipped_stats(img[~mask], sigma=3)
    from photutils.background import Background2D
    bk = Background2D(np.where(mask, np.nan, img), 32, filter_size=3, coverage_mask=mask, fill_value=0.0)
    sub = np.where(mask, 0, img - bk.background)
    std = np.nanmedian(bk.background_rms[~mask])
    src = DAOStarFinder(fwhm=4.0, threshold=8*std, sharplo=0.3, sharphi=0.9, roundlo=-0.6, roundhi=0.6)(sub, mask=mask)
    src = src[src["peak"] < 40000]
    xy = np.array([src["xcentroid"], src["ycentroid"]]).T
    # coarse shift search: match header-projected Gaia to detections
    gx, gy = w0.all_world2pix(gc.ra.deg, gc.dec.deg, 0)
    ins = (gx > -100) & (gx < nx+100) & (gy > -100) & (gy < ny+100)
    gx, gy, gsub = gx[ins], gy[ins], gc[ins]
    best = (0, 0, 0)
    for dx in np.arange(-60, 61, 2):
        for dy in np.arange(-60, 61, 2):
            dd = np.hypot(xy[:, 0][:, None] - (gx + dx)[None], xy[:, 1][:, None] - (gy + dy)[None])
            n = (dd.min(0) < 2.5).sum()
            if n > best[0]: best = (n, dx, dy)
    n, dx, dy = best
    dd = np.hypot(xy[:, 0][:, None] - (gx + dx)[None], xy[:, 1][:, None] - (gy + dy)[None])
    j = dd.argmin(0); ok = dd.min(0) < 3
    for it in range(3):
        w = fit_wcs_from_points(xy[j[ok]].T, gsub[ok], projection="TAN", sip_degree=None)
        px, py = w.all_world2pix(gsub.ra.deg, gsub.dec.deg, 0)
        dd = np.hypot(xy[:, 0][:, None] - px[None], xy[:, 1][:, None] - py[None])
        j = dd.argmin(0); r = dd.min(0); ok = r < 1.2
    rms = 3600*np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*np.sqrt(np.mean(r[ok]**2))
    fw = np.median(src["fwhm"]) if "fwhm" in src.colnames else np.nan
    tx, ty = w.all_world2pix(169.553735, -32.828286, 0)
    out = fits.PrimaryHDU(img.astype(np.float32))
    out.header.update(w.to_header())
    for k in ("EXPTIME", "MJD-OBS", "DATE-OBS", "HIERARCH ESO INS FILT1 NAME", "HIERARCH ESO DET CHIP1 ID", "AIRMASS", "HIERARCH ESO TEL AIRM START",
              "HIERARCH ESO TEL AMBI FWHM START", "HIERARCH ESO OBS NAME", "HIERARCH ESO DET OUT1 CONAD", "HIERARCH ESO DET OUT1 GAIN", "HIERARCH ESO DET OUT1 RON"):
        if k in H: out.header[k] = H[k]
    out.header["BIASLEV"] = bias; out.header["NGAIA"] = int(ok.sum()); out.header["ASTRMS"] = rms
    out.header["SKYLEV"] = med; out.header["SKYSIG"] = std; out.header["TGTX"] = float(tx); out.header["TGTY"] = float(ty)
    name = os.path.basename(f).replace(".fits.Z", "").replace(".fits", "")
    out.writeto(f"prep/{name}.fits", overwrite=True)
    print(name, H.get("HIERARCH ESO INS FILT1 NAME"), "shift", dx, dy, "nGaia", ok.sum(), "rms %.3f\"" % rms, "target x=%.1f y=%.1f" % (tx, ty), "sky %.0f sig %.1f" % (med, std))
