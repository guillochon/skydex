"""DECam instcal CCD -> 400x400 px stamp around HSC 44261340 with bad pixels (dqmask>0) set to NaN and a TAN WCS
refitted to Gaia DR3 stars in the stamp. usage: decam_prep.py ccd/*_ooi_*.fits   writes prep/<name>.fits"""
import sys, os, glob, warnings, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import fit_wcs_from_points
from astropy.coordinates import SkyCoord
from astropy.table import Table
from photutils.detection import DAOStarFinder
from astropy.stats import sigma_clipped_stats
warnings.filterwarnings("ignore")
try:
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception: pass
RA, DEC = 169.553735, -32.828286
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "prep"), exist_ok=True)
g = Table.read(os.path.join(HERE, "..", "..", "archive-sweep-2004-2013", "eso", "gaia_dr3_15arcmin.csv")); g = g[g["phot_g_mean_mag"] < 20.5]
gc = SkyCoord(g["ra"], g["dec"], unit="deg")
H2 = 200
for f in sys.argv[1:]:
    hd = fits.open(f); H0 = hd[0].header; H = hd[1].header; d = hd[1].data.astype(float)
    dq = glob.glob(f.replace("_ooi_", "_ood_"))
    if dq: d[fits.open(dq[0])[1].data > 0] = np.nan
    w = WCS(H); tx, ty = [float(v) for v in w.all_world2pix(RA, DEC, 0)]
    x0, y0 = int(round(tx)) - H2, int(round(ty)) - H2
    st = np.full((2*H2, 2*H2), np.nan)
    ys, xs = max(0, y0), max(0, x0); sub = d[ys:y0+2*H2, xs:x0+2*H2]
    st[ys-y0:ys-y0+sub.shape[0], xs-x0:xs-x0+sub.shape[1]] = sub
    sat = H.get("SATURATA", 4e4); st[st > 0.9*sat] = np.nan
    # local WCS: sample the TPV solution on the stamp, then refine with Gaia
    yy, xx = np.mgrid[0:2*H2:20, 0:2*H2:20]
    ra, de = w.all_pix2world(xx.ravel() + x0, yy.ravel() + y0, 0)
    wl = fit_wcs_from_points(np.array([xx.ravel(), yy.ravel()]), SkyCoord(ra, de, unit="deg"), projection="TAN")
    _, med, sd = sigma_clipped_stats(st[np.isfinite(st)])
    src = DAOStarFinder(fwhm=4.0, threshold=10*sd)(np.nan_to_num(st - med))
    n_ok, rms = 0, np.nan
    if src is not None and len(src) > 5:
        xy = np.c_[src["xcentroid"], src["ycentroid"]]
        px, py = wl.all_world2pix(gc.ra.deg, gc.dec.deg, 0); ins = (px > 5) & (px < 2*H2-5) & (py > 5) & (py < 2*H2-5)
        if ins.sum() >= 5:
            dd = np.hypot(xy[:, 0][:, None] - px[ins][None], xy[:, 1][:, None] - py[ins][None])
            j = dd.argmin(0); ok = dd.min(0) < 2.0
            if ok.sum() >= 5:
                wl = fit_wcs_from_points(xy[j[ok]].T, gc[ins][ok], projection="TAN")
                qx, qy = wl.all_world2pix(gc[ins][ok].ra.deg, gc[ins][ok].dec.deg, 0)
                r = np.hypot(qx - xy[j[ok], 0], qy - xy[j[ok], 1]); n_ok = int(ok.sum()); rms = float(np.sqrt(np.mean(r**2))*0.263)
    out = fits.PrimaryHDU(st.astype(np.float32)); out.header.update(wl.to_header())
    filt = "DECam_" + H0["FILTER"].split()[0]
    out.header["FILTER"] = filt
    for k in ("EXPTIME", "MJD-OBS", "DATE-OBS", "MAGZERO", "AIRMASS", "PROPID"):
        if k in H0: out.header[k] = H0[k]
    gain = np.mean([H.get("GAINA", 4.0), H.get("GAINB", 4.0)])
    out.header["HIERARCH ESO DET OUT1 CONAD"] = 1.0/gain  # scene_fit: gain = 1/CONAD (e-/ADU)
    out.header["HIERARCH ESO TEL AMBI FWHM START"] = 0.263*H.get("FWHM", 4.0)
    out.header["NGAIA"] = n_ok; out.header["ASTRMS"] = rms if np.isfinite(rms) else -1.0; out.header["SRCFILE"] = os.path.basename(f)
    name = os.path.basename(f).replace(".fits", "")
    out.writeto(os.path.join(HERE, "prep", name + ".fits"), overwrite=True)
    print(name, filt, "nGaia", n_ok, "rms %.3f\"" % rms, "fwhm %.2f\"" % (0.263*H.get("FWHM", np.nan)))
