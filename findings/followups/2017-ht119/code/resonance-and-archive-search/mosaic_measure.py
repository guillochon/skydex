"""Astrometry and photometry of 2017 HT119 on the reduced 2009 Mosaic-II frames.

    python mosaic_measure.py <fit.npz> <red_dir> <out_prefix> frame [frame ...]
For each frame: Gaia DR3 local affine solution, PSF fit at the prediction (free centre, PSF width from stars),
forced fit at the prediction, the same at 300 decoy positions, and 41x41 stamps. Writes <out_prefix>.json
and <out_prefix>_stamps.npz.
"""
import json, math, os, sys, warnings
from pathlib import Path
import numpy as np
from astropy.time import Time
from astropy.wcs import WCS
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import orb, astrom

warnings.simplefilter("ignore")
STN = "807"
GAIN = 2.6


def approx_wcs(h):
    hd = fits.Header()
    for k in ("CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2", "CD1_1", "CD1_2", "CD2_1", "CD2_2"):
        hd[k] = float(h[k])
    hd["CTYPE1"], hd["CTYPE2"] = "RA---TAN", "DEC--TAN"
    w = WCS(hd)
    x0, y0 = int(h["TRIM_X0"]), int(h["TRIM_Y0"])
    return lambda x, y: w.all_pix2world(np.asarray(x) + x0 + 1, np.asarray(y) + y0 + 1, 1)


def main():
    fit, red, prefix = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
    frames = sys.argv[4:]
    d = np.load(fit)
    res, stamps = [], {}
    rng = np.random.default_rng(2009)
    for fr in frames:
        z = np.load(red / f"{fr}_red.npz")
        img = z["img"].astype(np.float64)
        h = json.loads(str(z["hdr"]))
        t0 = Time(h["DATE-OBS"], scale="utc")
        tmid = Time(t0.jd + float(h["EXPTIME"]) / 2 / 86400, format="jd", scale="utc")
        X = orb.propagate(d["state"][None, :], float(d["t0"]), [tmid.tdb.jd])
        pra, pdec, _ = orb.astrometric(X, orb.observer_bary(tmid, STN))
        pra, pdec = float(pra[0, 0]), float(pdec[0, 0])
        p2s = approx_wcs(h)
        # first guess pixel from the approximate WCS; crop +-450 rows around it
        from scipy.optimize import minimize
        best = minimize(lambda p: sum(np.subtract(np.ravel(p2s(p[0], p[1])), [pra, pdec]) ** 2) * 1e8,
                        [img.shape[1] / 2, img.shape[0] / 2], method="Nelder-Mead",
                        options=dict(xatol=1e-3, fatol=1e-12, maxiter=4000)).x
        ylo = int(max(0, best[1] - 450))
        img = img[ylo:ylo + 900]
        h["TRIM_Y0"] = int(h["TRIM_Y0"]) + ylo
        best[1] -= ylo
        p2s = approx_wcs(h)
        sol = astrom.calibrate(img, p2s, pra, pdec, tmid.jyear, fwhm_guess=2.5, max_peak=40000,
                               gaia_radius_deg=0.1, order=3, rot_search=4)
        px, py, J = astrom.sky_to_pix(sol, pra, pdec, best[0], best[1])
        sky = float(np.median(img))
        noise = astrom.robust_sigma(img[max(0, int(py) - 60):int(py) + 60, max(0, int(px) - 60):int(px) + 60])
        s = sol["sig_psf"]
        forced = astrom.fit_psf(img, px, py, 4, sigma_pix=s, noise=noise, fix_xy=True)
        free = astrom.fit_psf(img, px, py, 4, sigma_pix=s, noise=noise)
        dec_snr = []
        for _ in range(300):
            x = rng.uniform(30, img.shape[1] - 30)
            y = rng.uniform(30, img.shape[0] - 30)
            f = astrom.fit_psf(img, x, y, 4, sigma_pix=s, noise=noise, fix_xy=True)
            if f:
                dec_snr.append(f["snr"])
        out = dict(frame=fr, utc_mid=tmid.isot, exptime=float(h["EXPTIME"]), filter=h["FILTER"],
                   pred_ra=pra, pred_dec=pdec, pred_x=px, pred_y=py, sky_adu=sky, noise_adu=noise,
                   n_ref=sol["n"], ref_rms_xi=sol["rms_xi"], ref_rms_eta=sol["rms_eta"],
                   psf_fwhm_arcsec=float(2.355 * s * abs(np.linalg.det(J)) ** 0.5), forced=forced, free=free,
                   decoy_snr=dec_snr)
        if free:
            ra, dec, ex, ey, _ = astrom.pix_to_sky(sol, free["x"], free["y"])
            # centroid error -> arcsec through the local Jacobian
            Jx = J @ np.diag([free["x_err"], free["y_err"]])
            cx, cy = float(np.hypot(*Jx[0])), float(np.hypot(*Jx[1]))
            out.update(ra=ra, dec=dec, sig_ra=float(np.hypot(cx, ex)), sig_dec=float(np.hypot(cy, ey)),
                       dra_pred=float((ra - pra) * math.cos(math.radians(pdec)) * 3600),
                       ddec_pred=float((dec - pdec) * 3600))
        res.append(out)
        xi, yi = int(round(px)), int(round(py))
        stamps[fr] = img[yi - 30:yi + 31, xi - 30:xi + 31] - sky
        print(fr, tmid.isot, f"pred px {px:.1f},{py:.1f}", f"refs {sol['n']} rms {sol['rms_xi']:.3f},{sol['rms_eta']:.3f}",
              f"forced snr {forced['snr'] if forced else None}",
              f"free snr {free['snr'] if free else None} d=({out.get('dra_pred')},{out.get('ddec_pred')})",
              f"decoy snr>=4 frac {np.mean(np.array(dec_snr) >= 4):.3f}", flush=True)
    json.dump(res, open(prefix + ".json", "w"), indent=1, default=float)
    np.savez_compressed(prefix + "_stamps.npz", **stamps)


if __name__ == "__main__":
    main()
