"""Download UVOT sky images (_sk) and exposure maps (_ex) for uvw2/uvm2/uvw1/u from the HEASARC archive."""
import os, collections, requests, psutil
from concurrent.futures import ThreadPoolExecutor
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from astropy.table import Table
from astropy.time import Time
HERE = os.path.dirname(os.path.abspath(__file__))
t = Table.read(os.path.join(HERE, "swiftuvlog.csv"))
code = {"UVW2": "uw2", "UVM2": "um2", "UVW1": "uw1", "U": "uuu"}
jobs = {}
for r in t:
    f = str(r["filter"]).strip()
    if f not in code: continue
    obs = str(r["obsid"]).zfill(11)
    ym = Time(r["start_time"], format="mjd").strftime("%Y_%m")
    jobs[(obs, code[f])] = ym
def get(k):
    (obs, c), ym = k
    out = []
    for kind in ("sk", "ex"):
        fn = f"sw{obs}{c}_{kind}.img.gz"; p = os.path.join(HERE, "data", fn)
        if os.path.exists(p) and os.path.getsize(p) > 0: out.append("have"); continue
        ok = False
        for ymx in (ym,):
            u = f"https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/{ymx}/{obs}/uvot/image/{fn}"
            r = requests.get(u, timeout=300)
            if r.status_code == 200:
                open(p, "wb").write(r.content); ok = True; break
        out.append("ok" if ok else f"MISSING {r.status_code}")
    return obs, c, out
with ThreadPoolExecutor(6) as ex:
    for res in ex.map(get, jobs.items()):
        print(*res, flush=True)
print("DONE", len(jobs))
