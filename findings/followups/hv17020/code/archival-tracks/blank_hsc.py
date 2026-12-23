"""Is the spot empty? Forced flux at each new measured position on the HSC-SSP PDR3 Wide coadds (r and i, 5 sigma about 26), and for
DECam/CFHT frames at the prediction.   python blank_hsc.py astrom.json out.json meas_*.json"""
import io, json, os, sys, math, concurrent.futures as cf
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates
import hsc_archive as H
C = os.path.expanduser("~/hv17020/hsccoadd"); os.makedirs(C, exist_ok=True)
T = [(a["name"], a["ra"], a["dec"], a.get("mag"), "measured") for a in json.load(open(sys.argv[1])) if a["name"].startswith("new") and "2012-09" not in a["name"]]
for f in sys.argv[3:]:
    T += [(r["name"], r["ra"], r["dec"], r["exp_mag"], "predicted") for r in json.load(open(f)) if "err" not in r and np.isfinite(r["sn0"]) and not (f.endswith("hsc.json"))]
def job(a):
    n, ra, dec, mag, kind = a; o = dict(name=n, ra=ra, dec=dec, kind=kind)
    for b in ("R", "I"):
        p = f"{C}/{ra:.5f}_{dec:.5f}_{b}.fits"
        if not os.path.exists(p):
            r = H.get(f"https://hsc-release.mtk.nao.ac.jp/das_cutout/pdr3/cgi-bin/cutout?ra={ra:.6f}&dec={dec:.6f}&sw=20asec&sh=20asec&type=coadd&image=on&filter=HSC-{b}&rerun=pdr3_wide", timeout=100)
            if not r.content.startswith(b"SIMPLE"): o[b] = None; continue
            open(p, "wb").write(r.content)
        with fits.open(p) as f:
            h = next(x for x in f if x.data is not None and x.data.ndim == 2); d = np.nan_to_num(h.data.astype(float)); w = WCS(h.header)
        s = 0.75 / 2.355 / 0.168; F = gaussian_filter(d, s) * 4 * math.pi * s * s                 # PSF flux of a point source, zero point 27
        x, y = w.all_world2pix(ra, dec, 0); v = F[10:-10, 10:-10]; md = np.percentile(v, 40); sg = np.percentile(v, 50) - np.percentile(v, 16)
        g = map_coordinates(F, [[y], [x]], order=1)[0] - 0 * md
        Y, X = np.mgrid[:F.shape[0], :F.shape[1]]; near = np.hypot(X - x, Y - y) * .168 < 1.0
        o[b] = dict(flux=float(g), sky_sigma=float(sg), mag=float(27 - 2.5 * math.log10(g)) if g > 0 else None, sn=float(g / sg), max_1as_mag=float(27 - 2.5 * math.log10(max(F[near].max(), 1e-3))))
    return o
with cf.ThreadPoolExecutor(4) as ex: out = list(ex.map(job, T))
json.dump(out, open(sys.argv[2], "w"), indent=1)
for o in out: print(o["name"], o["kind"], *(f"{b}: mag {o[b]['mag'] and round(o[b]['mag'],2)} S/N {o[b]['sn']:.1f} brightest<1as {o[b]['max_1as_mag']:.2f}" if o.get(b) else f"{b}: none" for b in "RI"))
