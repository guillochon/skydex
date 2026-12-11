"""Off-epoch null for the DECam forced photometry: the forced PSF flux at each exposure's predicted position (the
'target sky spot'), measured in every OTHER cached CCD that covers the same spot at a time when PSDN01 is > 10"
away. Static sources or background bias at a spot would show up here; a moving body would not.
Flux is expressed as the ratio to the flux PSDN01 would have in that other exposure's band (same H values as
flux_test.py), with the noise from that exposure's decoys (measure_decam.py).

    python offepoch_null.py MEAS.json CACHE_DIR FLUXTEST.json OUT.json
"""
import os, json, math, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.environ.get("P9WATCH_PATH", "p9watch-src"))  # p9watch package (J. Guillochon; not public)
from p9watch import decam

meas = {r["expnum"]: r for r in json.load(open(sys.argv[1])) if r.get("status") == "measured"}
cache = Path(sys.argv[2])
ft = {x["expnum"]: x for x in json.load(open(sys.argv[3]))["rows"]}
imgs = {}
for e, r in meas.items():
    z = np.load(cache / (r["file"].replace(".fits.fz", "") + ".npz"))
    img = z["img"].astype(float)
    h1 = json.loads(str(z["h1"]))
    imgs[e] = (img, decam.TPV(h1), float(h1.get("SATURATE", 4e4)))


def forced(img, x, y, s, bgr=(12, 18)):
    h = 20
    xi, yi = int(round(x)), int(round(y))
    if not (h <= xi < img.shape[1] - h and h <= yi < img.shape[0] - h):
        return np.nan
    b = img[yi - h:yi + h + 1, xi - h:xi + h + 1]
    yy, xx = np.mgrid[yi - h:yi + h + 1, xi - h:xi + h + 1]
    r = np.hypot(xx - x, yy - y)
    ann = b[(r >= bgr[0]) & (r <= bgr[1])]
    ann = ann[np.isfinite(ann)]
    if ann.size < 50:
        return np.nan
    Pm = np.exp(-r ** 2 / (2 * s * s)) / (2 * math.pi * s * s)
    m = r <= 3 * s + 1
    d = b[m] - np.median(ann)
    if not np.all(np.isfinite(d)):
        return np.nan
    return float(np.sum(d * Pm[m]) / np.sum(Pm[m] ** 2))


out = []
for a, ra_ in meas.items():          # target spot of exposure a
    for b, rb in meas.items():
        if a == b:
            continue
        sep = math.hypot((ra_["pred_ra"] - rb["pred_ra"]) * math.cos(math.radians(ra_["pred_dec"])),
                         ra_["pred_dec"] - rb["pred_dec"]) * 3600
        if sep < 10:
            continue
        img, w, sat = imgs[b]
        x, y = w.pix(ra_["pred_ra"], ra_["pred_dec"])
        if not (25 <= x < img.shape[1] - 25 and 25 <= y < img.shape[0] - 25):
            continue
        s_psf = rb["fwhm_arcsec"] / 2.3548 / 0.263
        im = img - np.nanmedian(img[max(0, int(y) - 300):int(y) + 300, max(0, int(x) - 300):int(x) + 300])
        f = forced(im, float(x), float(y), s_psf)
        if not np.isfinite(f):
            continue
        fpred_b = rb["forced_flux"] / ft[b]["ratio"] if ft[b]["ratio"] != 0 else np.nan
        out.append(dict(spot_of=a, spot_known=ra_["known"], measured_in=b, band=rb["band"], sep_body_arcsec=sep,
                        snr=f / rb["forced_noise"], ratio=f / fpred_b, ratio_err=rb["forced_noise"] / fpred_b))
snr = np.array([o["snr"] for o in out])
by_spot = {}
for o in out:
    by_spot.setdefault(o["spot_of"], []).append(o)
summ = {}
for k, v in by_spot.items():
    w = np.array([1 / o["ratio_err"] ** 2 for o in v]); r = np.array([o["ratio"] for o in v])
    summ[k] = dict(n=len(v), known=meas[k]["known"], null_ratio=float(np.sum(w * r) / w.sum()), null_err=float(1 / math.sqrt(w.sum())),
                   max_snr=float(max(o["snr"] for o in v)))
res = dict(n_pairs=len(out), snr_mean=float(snr.mean()), snr_std=float(snr.std()), frac_gt3=float(np.mean(snr > 3)),
           spots=summ, pairs=out)
Path(sys.argv[4]).write_text(json.dumps(res, indent=1))
print({k: v for k, v in res.items() if k not in ("pairs", "spots")})
for k, v in sorted(summ.items(), key=lambda kv: int(kv[0])):
    print(k, v)
