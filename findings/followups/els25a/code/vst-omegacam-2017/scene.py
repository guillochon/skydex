"""Scene-modelled forced photometry of ELS25A on KiDS DR5 coadd cutouts, with an empirical null.

The static sky near the prediction is modelled with the Legacy Surveys DR10 Tractor sources (positions fixed; PSF-type
sources as the KiDS PSF, extended ones as a Gaussian of sigma^2 = sigma_psf^2 + (r_half / 1.177)^2), plus a constant
background and the trailed mover model of forced.py (the coadd's exposures, start to end). Two variants:
  free  : all static amplitudes and the mover amplitude fitted together (linear least squares, 8" box);
  fixed : static fluxes fixed at the LS DR10 catalogue flux in the same band (KiDS PHOTZP = 0 AB), only the
          background and the mover fitted.
Flux scale: the same fit run on isolated LS PSF-type stars (r 18.5-22) gives the zero point of the model flux.
Null: the identical fit with the mover placed at 1500 random places in the cutout (same local scene treatment).
S/N = flux / robust std of the null; p = fraction of null fluxes >= the measured one.

python scene.py kids4.json OUT.json
"""
import json, math, sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
sys.path.insert(0, str(Path(__file__).resolve().parent))
from forced import ls_cat, model, COL

rng = np.random.default_rng(17)
BOX = 8.0   # arcsec half-size


def gauss(shape, x, y, s):
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    g = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s * s))
    return g / (2 * np.pi * s * s)


def fit(img, cx, cy, rel, fwhm, src, pix, band, fixed=False):
    n = int(BOX / pix)
    xi, yi = int(round(cx)), int(round(cy))
    if xi - n < 0 or yi - n < 0 or xi + n >= img.shape[1] or yi + n >= img.shape[0]:
        return np.nan
    st = img[yi - n:yi + n + 1, xi - n:xi + n + 1].copy()
    if not np.isfinite(st).all():
        return np.nan
    ox, oy = xi - n, yi - n
    trs = [((cx - ox + a[0], cy - oy + a[1]), (cx - ox + b[0], cy - oy + b[1])) for a, b in rel] if rel else [((cx - ox, cy - oy), (cx - ox, cy - oy))]
    comps = [np.ones_like(st), model(st.shape, trs, fwhm)]
    sp = fwhm / 2.3548
    statics = []
    for s in src:
        x, y = s["x"] - ox, s["y"] - oy
        if -3 / pix < x < st.shape[1] + 3 / pix and -3 / pix < y < st.shape[0] + 3 / pix:
            sig = math.hypot(sp, s["r_half"] / pix / 1.177)
            statics.append((gauss(st.shape, x, y, sig), s["F_cat"]))
    if fixed:
        for g, F in statics:
            st -= g * F
    else:
        comps += [g for g, _ in statics]
    A = np.stack([c.ravel() for c in comps], 1)
    coef, *_ = np.linalg.lstsq(A, st.ravel(), rcond=None)
    return float(coef[1])


def one(k):
    h = fits.open(k["sci"])[0]
    img = h.data.astype(float)
    w = WCS(h.header)
    pix = abs(h.header["CD1_1"]) * 3600
    fwhm = h.header["PSF_FWHM"] / pix
    band = k["label"].split("_")[-1][0]
    cx, cy = (float(v) for v in w.all_world2pix(k["ra"], k["dec"], 0))
    ex = k["exposures"]
    t = np.array([e["mjd_mid"] for e in ex])
    X = np.array([w.all_world2pix(e["ra"], e["dec"], 0) for e in ex], float)
    Af = np.polyfit(t, X, 1)
    rel = []
    for e in ex:
        t0, t1 = e["mjd_start"], e["mjd_start"] + e["exptime"] / 86400
        xs, ys = np.polyval(Af[:, 0], [t0, t1]), np.polyval(Af[:, 1], [t0, t1])
        rel.append(((xs[0] - cx, ys[0] - cy), (xs[1] - cx, ys[1] - cy)))
    half = img.shape[0] * pix / 3600 / 2
    cat = ls_cat(k["ra"], k["dec"], half)
    src = []
    for c in cat:
        x, y = (float(v) for v in w.all_world2pix(c["ra"], c["dec"], 0))
        f = c["flux"].get(band, 0)
        src.append(dict(x=x, y=y, type=c["type"], r_half=c.get("shape_r", 0.0) or 0.0, F_cat=max(f, 0) * 1e-9,
                        mag=22.5 - 2.5 * math.log10(f) if f > 0 else 99))
    # flux scale from isolated PSF stars
    xy = np.array([[s["x"], s["y"]] for s in src])
    zps = []
    for i, s in enumerate(src):
        if s["type"] == "PSF" and 17.5 < s["mag"] < 22.5:
            d = np.hypot(xy[:, 0] - s["x"], xy[:, 1] - s["y"])
            if np.sort(d)[1] * pix < 4:
                continue
            others = [o for j, o in enumerate(src) if j != i]
            F = fit(img, s["x"], s["y"], None, fwhm, others, pix, band)
            if np.isfinite(F) and F > 0:
                zps.append(s["mag"] + 2.5 * math.log10(F))
    zp = float(np.median(zps)) if zps else 0.0
    for s in src:     # catalogue flux -> model flux units, for the fixed variant
        s["F_cat"] = 10 ** (-0.4 * (s["mag"] - zp)) if s["mag"] < 90 else 0.0
    out = dict(label=k["label"], band=band, utc_mean=k["utc_mean"], fwhm_arcsec=h.header["PSF_FWHM"], n_zp=len(zps), zp=zp,
               zp_spread=float(np.std(zps)) if zps else None, V_pred=k["V"], mag_pred=k["V"] + COL[band])
    for variant in ("free", "fixed"):
        F = fit(img, cx, cy, rel, fwhm, src, pix, band, fixed=(variant == "fixed"))
        nulls = []
        while len(nulls) < 1500:
            x, y = rng.uniform(50, img.shape[1] - 50), rng.uniform(50, img.shape[0] - 50)
            v = fit(img, x, y, rel, fwhm, src, pix, band, fixed=(variant == "fixed"))
            if np.isfinite(v):
                nulls.append(v)
        nulls = np.array(nulls)
        sig = 1.4826 * np.median(np.abs(nulls - np.median(nulls)))
        Fp = 10 ** (-0.4 * (out["mag_pred"] - zp))
        out[variant] = dict(flux=F, sigma=float(sig), null_median=float(np.median(nulls)), snr=float((F - np.median(nulls)) / sig),
                            p_null=float(np.mean(nulls >= F)), snr_expected=float(Fp / sig),
                            mag=float(zp - 2.5 * math.log10(F)) if F > 0 else None,
                            mag_err=float(1.0857 * sig / F) if F > 0 else None, lim5=float(zp - 2.5 * math.log10(5 * sig)))
    print(json.dumps(out))
    return out


if __name__ == "__main__":
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    K = json.load(open(sys.argv[1]))
    res = [one(k) for k in K]
    Path(sys.argv[2]).write_text(json.dumps(res, indent=1))
