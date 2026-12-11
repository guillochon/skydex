"""Astrometry and photometry of 2017 HT119 on cached DECam instcal stamps (decam_fetch.py).

    python decam_measure.py <fit.npz> <cache_dir> <out_prefix>

Per CCD stamp: Community Pipeline TPV WCS (astropy) as the starting solution, then a local
quadratic fit to Gaia DR3 at the epoch (astrom.calibrate); PSF fit (width from the stars) free and forced at
the prediction; 300 decoy forced fits for the false-positive rate; magnitude from MAGZERO; 5-sigma PSF depth;
Legacy Surveys DR10/DR11 template at the measured position (a stationary source there would show).
Writes <out_prefix>.json and <out_prefix>_stamps.npz.
"""
import json, math, os, sys, warnings
from pathlib import Path
import io
import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import orb, astrom

warnings.simplefilter("ignore")
STN = "W84"


LS_CUT = "https://www.legacysurvey.org/viewer/fits-cutout"
LS_LAYERS = ("ls-dr11", "ls-dr10")
PIX, LS_PIX = 0.263, 0.262


def template_flux(ra, dec, band, sig_pix_decam):
    """Forced PSF flux (zp 25) and S/N at (ra, dec) in the first Legacy Surveys coadd layer with this band."""
    for layer in LS_LAYERS:
        r = requests.get(LS_CUT, params=dict(ra=f"{ra:.6f}", dec=f"{dec:.6f}", layer=layer, pixscale=LS_PIX,
                                              bands=band, size=61), headers={"User-Agent": "skydex-precovery"},
                         timeout=300)
        if r.status_code != 200 or not r.content.startswith(b"SIMPLE"):
            continue
        with fits.open(io.BytesIO(r.content)) as h:
            a = np.asarray(h[0].data, np.float64) * 10.0          # nanomaggies (zp 22.5) -> zp 25
            w = WCS(h[0].header).celestial
        if a.ndim == 3:
            a = a[0]
        x, y = w.all_world2pix(ra, dec, 0)
        s = max(sig_pix_decam * PIX / LS_PIX, 1.0)
        f = astrom.fit_psf(a, float(x), float(y), 4, sigma_pix=s, noise=astrom.robust_sigma(a), fix_xy=True)
        return dict(layer=layer, flux=f["flux"] if f else None, snr=f["snr"] if f else None)
    return None


def main():
    fit, cache, prefix = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
    d = np.load(fit)
    rng = np.random.default_rng(2013)
    res, stamps = [], {}
    for f in sorted(cache.glob("*.npz")):
        z = np.load(f)
        img = z["img"].astype(np.float64)
        h0, h1 = fits.Header.fromstring(str(z["h0"])), fits.Header.fromstring(str(z["h1"]))
        x0, y0 = int(z["x0"]), int(z["y0"])
        band = h0.get("FILTER", "?")[0]
        exptime = float(h0["EXPTIME"])
        tmid = Time(float(h0["MJD-OBS"]) + exptime / 2 / 86400, format="mjd", scale="utc")
        X = orb.propagate(d["state"][None, :], float(d["t0"]), [tmid.tdb.jd])
        pra, pdec, _ = orb.astrometric(X, orb.observer_bary(tmid, STN))
        pra, pdec = float(pra[0, 0]), float(pdec[0, 0])
        wcs = WCS(h1)
        w_sky = lambda x, y: wcs.all_pix2world(np.asarray(x, float) + x0, np.asarray(y, float) + y0, 0)
        sat = float(h1.get("SATURATE", 4e4))
        try:
            sol = astrom.calibrate(img, w_sky, pra, pdec,
                                   tmid.jyear, fwhm_guess=4.0, max_peak=0.8 * sat, order=2, gaia_radius_deg=0.06)
        except Exception as e:      # noqa: BLE001
            print(f.name, "calibration failed", e)
            continue
        px0, py0 = wcs.all_world2pix(pra, pdec, 0)
        px0, py0 = float(px0) - x0, float(py0) - y0
        px, py, J = astrom.sky_to_pix(sol, pra, pdec, float(px0), float(py0))
        if not (20 <= px < img.shape[1] - 20 and 20 <= py < img.shape[0] - 20):
            print(f.name, "prediction off the stamp/CCD edge", px, py)
            continue
        noise = astrom.robust_sigma(img[max(0, int(py) - 80):int(py) + 80, max(0, int(px) - 80):int(px) + 80])
        s = sol["sig_psf"]
        forced = astrom.fit_psf(img, px, py, 5, sigma_pix=s, noise=noise, fix_xy=True)
        free = astrom.fit_psf(img, px, py, 5, sigma_pix=s, noise=noise)
        dec_snr = []
        for _ in range(300):
            x = rng.uniform(30, img.shape[1] - 30)
            y = rng.uniform(30, img.shape[0] - 30)
            ff = astrom.fit_psf(img, x, y, 5, sigma_pix=s, noise=noise, fix_xy=True)
            if ff:
                dec_snr.append(ff["snr"])
        zp = float(h0.get("MAGZERO", 0) or 0)
        flux_err = 2 * math.pi * s * s * forced["amp_err"] if forced else np.nan
        out = dict(file=str(z["fname"]), hdu=int(z["hdu"]), ccd=str(h1.get("EXTNAME")), utc_mid=tmid.isot, band=band,
                   exptime=exptime, pred_ra=pra, pred_dec=pdec, n_ref=sol["n"], ref_rms_xi=sol["rms_xi"],
                   ref_rms_eta=sol["rms_eta"], fwhm_arcsec=2.355 * s * 0.263, zp=zp,
                   depth5=zp - 2.5 * math.log10(5 * flux_err) if zp and flux_err > 0 else None,
                   forced=forced, free=free, decoy_snr=dec_snr,
                   decoy_frac_ge_forced=float(np.mean(np.array(dec_snr) >= (forced["snr"] if forced else 99))))
        if free and free["snr"] > 0:
            ra, dec, ex, ey, _ = astrom.pix_to_sky(sol, free["x"], free["y"])
            Jx = J @ np.diag([free["x_err"], free["y_err"]])
            cx, cy = float(np.hypot(*Jx[0])), float(np.hypot(*Jx[1]))
            out.update(ra=ra, dec=dec, sig_ra=float(np.hypot(cx, ex)), sig_dec=float(np.hypot(cy, ey)),
                       dra_pred=float((ra - pra) * math.cos(math.radians(pdec)) * 3600),
                       ddec_pred=float((dec - pdec) * 3600),
                       mag=zp - 2.5 * math.log10(free["flux"]) if zp and free["flux"] > 0 else None,
                       mag_err=1.0857 / free["snr"])
            try:
                out["template"] = template_flux(ra, dec, band, s)
                if out["template"] and out["template"]["flux"] is not None:
                    out["template"]["mag"] = 25 - 2.5 * math.log10(out["template"]["flux"]) \
                        if out["template"]["flux"] > 0 else None
            except Exception as e:  # noqa: BLE001
                out["template"] = dict(error=str(e)[:200])
        res.append(out)
        xi, yi = int(round(px)), int(round(py))
        stamps[f.stem] = img[yi - 30:yi + 31, xi - 30:xi + 31] - np.median(img)
        print(f.stem, band, exptime, f"refs {sol['n']} rms {sol['rms_xi']:.3f},{sol['rms_eta']:.3f}",
              f"forced snr {forced['snr'] if forced else float('nan'):.1f}",
              f"free snr {free['snr'] if free else float('nan'):.1f}",
              f"d=({out.get('dra_pred', float('nan')):+.2f},{out.get('ddec_pred', float('nan')):+.2f})",
              f"depth5 {out['depth5'] if out['depth5'] else float('nan'):.2f} mag {out.get('mag') or float('nan'):.2f}",
              f"decoy>=forced {out['decoy_frac_ge_forced']:.3f}", f"tmpl {out.get('template')}", flush=True)
    json.dump(res, open(prefix + ".json", "w"), indent=1, default=float)
    np.savez_compressed(prefix + "_stamps.npz", **stamps)


if __name__ == "__main__":
    main()
