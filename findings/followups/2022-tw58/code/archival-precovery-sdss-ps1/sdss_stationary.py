"""Is the 2007-12-19 SDSS source a fixed object? Forced PSF flux at its position in the PS1 r and i stacks
(2010-2014), and in the SDSS run 7265 (2008-01-01) frames if they cover the spot. -> sdss_stationary.json"""
import bz2, json, math, sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import ps1util as U   # noqa: E402

m = {x["band"]: x for x in json.load(open("sdss_meas.json")) if "007243" in x["file"]}
ra, dec = m["r"]["ra"], m["r"]["dec"]


def forced(img, x, y, s):
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    p = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s * s)); k = p > 0.01
    nz = U.robust_sigma(img)
    f = float((img[k] * p[k]).sum() / (p[k] ** 2).sum()) * 2 * math.pi * s * s
    ef = nz / math.sqrt((p[k] ** 2).sum()) * 2 * math.pi * s * s
    return f, ef


out = {}
for b in "ri":
    st = U.files(ra, dec, "stack", b)[0]
    h, a, w = U.cutout(st["filename"], ra, dec, 240)
    a = np.nan_to_num(a - np.nanmedian(a)) * 10 ** (-0.4 * (U.zp_image(h) - 25))
    x, y = w.all_world2pix(ra, dec, 0)
    f, ef = forced(a, float(x), float(y), 1.2 / 2.355 / 0.25)
    out[f"ps1_stack_{b}"] = dict(flux=f, err=ef, snr=f / ef, mag_object_sdss=m[b]["mag"],
                                 lim5=25 - 2.5 * math.log10(5 * ef),
                                 snr_expected_if_fixed=10 ** (-0.4 * (m[b]["mag"] - 25)) / ef)
for b in "ri":
    for fld in ("0126", "0127"):
        with fits.open(bz2.open(f"sdss/frame-{b}-007265-3-{fld}.fits.bz2")) as hd:
            img = hd[0].data.astype(float); w = WCS(hd[0].header)
        x, y = w.all_world2pix(ra, dec, 0)
        if 45 < x < img.shape[1] - 45 and 45 < y < img.shape[0] - 45:
            break
    else:
        continue
    sub = img[int(y) - 40:int(y) + 41, int(x) - 40:int(x) + 41]
    f, ef = forced(sub - np.median(sub), 40 + float(x) - int(x), 40 + float(y) - int(y), m[b]["psf_sigma_pix"] * 1.5)
    out[f"sdss_2008_{b}"] = dict(flux_nmgy=f, err=ef, snr=f / ef, snr_expected_if_fixed=10 ** (-0.4 * (m[b]["mag"] - 22.5)) / ef)
json.dump(out, open("sdss_stationary.json", "w"), indent=1)
for k, v in out.items():
    print(k, {kk: round(vv, 2) for kk, vv in v.items()})
