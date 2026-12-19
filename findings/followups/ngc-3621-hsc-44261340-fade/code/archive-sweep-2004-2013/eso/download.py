"""Download raw ESO frames anonymously: python download.py <outdir> <dp_id> [<dp_id> ...] (or @listfile)."""
import sys, os, requests
from concurrent.futures import ThreadPoolExecutor
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
ids = []
for a in sys.argv[2:]:
    ids += [l.strip() for l in open(a[1:])] if a.startswith("@") else [a]
def get(i):
    base = os.path.join(out, i.replace(":", "_"))
    if any(os.path.exists(base + e) for e in (".fits", ".fits.Z", ".fits.fz", ".fits.gz")): return
    r = requests.get("https://dataportal.eso.org/dataPortal/file/" + i, timeout=600, stream=True)
    cd = r.headers.get("Content-Disposition", "")
    ext = ".fits.Z" if ".Z" in cd else ".fits.fz" if ".fz" in cd else ".fits.gz" if ".gz" in cd else ".fits"
    if r.status_code != 200: print("FAIL", i, r.status_code); return
    with open(base + ext + ".part", "wb") as f:
        for ch in r.iter_content(1 << 20): f.write(ch)
    os.replace(base + ext + ".part", base + ext); print("ok", i, ext)
with ThreadPoolExecutor(4) as ex: list(ex.map(get, ids))
