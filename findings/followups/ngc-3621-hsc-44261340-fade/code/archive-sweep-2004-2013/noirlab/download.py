"""Download NOIRLab archive files selected by a pandas query on ../noirlab_files.csv.
usage: python download.py "<query>" [maxfiles]"""
import sys, os, pandas as pd, requests, concurrent.futures as cf, psutil
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
d = pd.read_csv(os.path.join(os.path.dirname(__file__), "..", "noirlab_files.csv"))
s = d.query(sys.argv[1])
if len(sys.argv) > 2: s = s.head(int(sys.argv[2]))
out = os.path.join(os.path.dirname(__file__), "data")
def get(row):
    fn = os.path.join(out, os.path.basename(row.archive_filename))
    if os.path.exists(fn) and os.path.getsize(fn) > 0: return fn, "exists"
    r = requests.get(f"https://astroarchive.noirlab.edu/api/retrieve/{row.md5sum}/", timeout=600)
    if r.status_code != 200: return fn, f"HTTP {r.status_code} {r.text[:120]}"
    with open(fn + ".part", "wb") as f: f.write(r.content)
    os.replace(fn + ".part", fn); return fn, f"{len(r.content)/1e6:.1f} MB"
with cf.ThreadPoolExecutor(6) as ex:
    for fn, st in ex.map(get, s.itertuples()): print(os.path.basename(fn), st, flush=True)
