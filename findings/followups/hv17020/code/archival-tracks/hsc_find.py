"""Locate the HSC-SSP PDR3 Wide CCD that holds the prediction for each SSP visit listed by SSOIS (headers only, by HTTP range).
    python hsc_find.py refit.json ssois.tsv hsc_ccds.csv"""
import csv, json, re, sys, warnings, concurrent.futures as cf
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import hsc_archive as H, track as T
warnings.simplefilter("ignore")
B = "https://hsc-release.mtk.nao.ac.jp/archive/filetree/pdr3_wide/"
fit = json.load(open(sys.argv[1]))
rows = [r for r in csv.DictReader(open(sys.argv[2], encoding="utf8"), delimiter="\t") if "HSC" in r["Telescope/Instrument"] and r["Image_target"] == "SSP-Wide"]
V = {int(r["Image"][4:10]): r for r in rows}
FD = {"HSC-g": "HSC-G", "HSC-r2": "HSC-R2", "HSC-i2": "HSC-I2", "HSC-z": "HSC-Z", "HSC-Y": "HSC-Y"}
P = [x.strip("/") for x in H.ls(B) if re.match(r"\d{5}/", x)]
def url(p, f, v, c): return f"{B}{p}/{f}/corr/CORR-{v:07d}-{c:03d}.fits"
def head(p, f, v, c): return H.S.head(url(p, f, v, c), auth=H.auth(), timeout=30).status_code == 200
def pointing(v):
    f = FD[V[v]["Filter"]]
    rng = [p for p in P if (1950 <= int(p) <= 2140 if v < 150000 else int(p) > 2700)]
    for c in (49,):
        for p in rng:
            if head(p, f, v, c): return v, p
    return v, None
def hdr(p, f, v, c, n=40319):
    r = H.get(url(p, f, v, c), headers={"Range": f"bytes=0-{n}"}, timeout=60)
    if n < 100000 and len(re.findall(rb"END {77}", r.content)) < 2: return hdr(p, f, v, c, 201599)
    b = r.content; out = []; o = 0
    for _ in range(2):
        e = re.search(rb"END {77}", b[o:]); n = o + e.start() + 80
        h = fits.Header.fromstring(b[o:n].decode("ascii")); out.append(h); o = -(-n // 2880) * 2880
        if h.get("NAXIS", 0) and len(out) == 1: pass
    return out
def locate(a):
    v, p = a; f = FD[V[v]["Filter"]]
    if not p: return dict(visit=v, filter=f, date=V[v]["MJD"], status="not in PDR3 Wide")
    h0, h1 = hdr(p, f, v, 49)
    mid = (h0["MJD-STR"] + h0["MJD-END"]) / 2
    ra, dec, *_ = T.ephem(fit, Time([mid], format="mjd", scale="utc"), "T09")
    best = None
    w0 = WCS(h1, relax=True)
    x, y = w0.wcs_world2pix(ra[0], dec[0], 0)
    # focal-plane guess from the reference visit's inter-CCD offsets in CCD-49 pixels
    order = sorted(GEO, key=lambda c: np.hypot(GEO[c][0] - x, GEO[c][1] - y))[:4]
    for c in order:
        try: a0, a1 = hdr(p, f, v, c)
        except Exception: continue
        w = WCS(a1, relax=True)
        px, py = w.all_world2pix(ra[0], dec[0], 0, quiet=True)
        nx, ny = a1.get("ZNAXIS1", a1["NAXIS1"]), a1.get("ZNAXIS2", a1["NAXIS2"])
        m = float(min(px, py, nx - 1 - px, ny - 1 - py))
        if best is None or m > best[0]: best = (m, c, float(px), float(py))
    ok = best and best[0] > 5
    return dict(visit=v, pointing=p, filter=f, date=Time(mid, format="mjd").isot[:19], mid_mjd=mid, exptime=h0["EXPTIME"], ccd=best[1] if best else None,
                x=best[2], y=best[3], margin_px=best[0], ra=ra[0], dec=dec[0], status="on CCD" if ok else "off CCD", url=url(p, f, v, best[1]))
# camera geometry from visit 124594
def geo(c):
    try:
        h0, h1 = hdr("02037", "HSC-R2", 124594, c)
        ra, dec = WCS(h1, relax=True).all_pix2world(1023, 2087, 0); return c, float(ra), float(dec), h1
    except Exception as e: return c, None, None, str(e)[:80]
import os, pickle
CACHE = os.path.expanduser("~/hv17020/hsc_geo.pkl")
if not os.path.exists(CACHE):
  with cf.ThreadPoolExecutor(4) as ex: g = list(ex.map(geo, [c for c in range(104) if c != 9]))
  pickle.dump(g, open(CACHE, "wb"))
g = pickle.load(open(CACHE, "rb"))
w49 = WCS([x for x in g if x[0] == 49][0][3], relax=True)
GEO = {c: tuple(map(float, w49.wcs_world2pix(a, d, 0))) for c, a, d, _ in g if a is not None}
print(len(GEO), "CCDs in geometry", flush=True)
nights = {}
for v in V: nights.setdefault((int(float(V[v]["MJD"])), V[v]["Filter"]), []).append(v)
def night(vs):
    for v in vs[:2]:                      # a visit can be missing: try a second one
        p = pointing(v)[1]
        if p: return [(q, p if head(p, FD[V[q]["Filter"]], q, 49) or head(p, FD[V[q]["Filter"]], q, 50) else None) for q in vs]
    return [(q, None) for q in vs]
PC = os.path.expanduser("~/hv17020/hsc_pointings.json")
if not os.path.exists(PC):
    with cf.ThreadPoolExecutor(6) as ex: pt = sum(ex.map(night, nights.values()), [])
    json.dump(pt, open(PC, "w"))
pt = json.load(open(PC))
print(sum(p is not None for _, p in pt), "of", len(pt), "visits in PDR3 Wide", flush=True)
with cf.ThreadPoolExecutor(4) as ex: out = list(ex.map(locate, pt))
k = "visit pointing filter date mid_mjd exptime ccd x y margin_px ra dec status url".split()
with open(sys.argv[3], "w", newline="") as f:
    w = csv.DictWriter(f, k); w.writeheader(); w.writerows(out)
for r in out: print(r["visit"], r["filter"], r["date"], r.get("ccd"), r.get("margin_px") and round(r["margin_px"]), r["status"], flush=True)
