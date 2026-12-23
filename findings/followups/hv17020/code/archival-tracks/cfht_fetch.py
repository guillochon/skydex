"""CFHT MegaCam processed (Elixir) single CCDs holding the prediction, via CADC (public). python cfht_fetch.py refit.json ssois.tsv OUTDIR cfht_ccds.csv"""
import csv, json, os, sys, warnings, concurrent.futures as cf
import numpy as np, requests
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import track as T
warnings.simplefilter("ignore")
fit = json.load(open(sys.argv[1])); D = sys.argv[3]; os.makedirs(D, exist_ok=True)
rows = [r for r in csv.DictReader(open(sys.argv[2], encoding="utf8"), delimiter="\t") if "CFHT" in r["Telescope/Instrument"] and not r["Filter"].startswith(("U", "CAHK"))]
U = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync"
def job(r):
    im = r["Image"]; t = Time(float(r["MJD"]) , format="mjd", scale="utc")
    ra, dec, *_ = T.ephem(fit, t[None] if t.isscalar else t, "T14")
    p = f"{D}/{im}.fits"
    if not os.path.exists(p):
        q = requests.get(U, params={"ID": f"cadc:CFHT/{im}.fits.fz", "CIRCLE": f"{ra[0]:.6f} {dec[0]:.6f} 0.045"}, timeout=110, headers={"User-Agent": "precovery-script"})
        if q.content.startswith(b"SIMPLE") and len(q.content) % 2880: return dict(image=im, status="truncated")
        if not q.content.startswith(b"SIMPLE"): return dict(image=im, status=f"HTTP {q.status_code} {q.text[:150]!r}")
        open(p, "wb").write(q.content)
    out = []
    with fits.open(p) as f:
        for k, h in enumerate(f):
            if h.data is None or h.data.ndim != 2: continue
            x, y = WCS(h.header).all_world2pix(ra[0], dec[0], 0)
            m = min(x, y, h.data.shape[1] - 1 - x, h.data.shape[0] - 1 - y); out.append((float(m), k, h.header.get("EXTNAME"), float(x), float(y), h.data.shape))
        h0 = f[0].header
        b = max(out) if out else (None,) * 6
        H = f[b[1]].header if out else h0
        return dict(image=im, status="ok", date=H.get("DATE-OBS", h0.get("DATE-OBS")), utc=H.get("UTC-OBS", h0.get("UTC-OBS")), mjd=H.get("MJD-OBS", h0.get("MJD-OBS")), filter=r["Filter"], exptime=H.get("EXPTIME", h0.get("EXPTIME")), object=r["Image_target"], hdu=b[1], ext=b[2], x=b[3], y=b[4], margin_px=b[0], shape=str(b[5]), path=os.path.basename(p))
with cf.ThreadPoolExecutor(4) as ex: out = list(ex.map(job, rows))
k = "image status date utc mjd filter exptime object hdu ext x y margin_px shape path".split()
with open(sys.argv[4], "w", newline="") as f: w = csv.DictWriter(f, k); w.writeheader(); w.writerows(out)
for r in out: print(*[r.get(a) for a in ("image", "status", "date", "utc", "filter", "exptime", "ext", "x", "y", "margin_px", "shape")])
