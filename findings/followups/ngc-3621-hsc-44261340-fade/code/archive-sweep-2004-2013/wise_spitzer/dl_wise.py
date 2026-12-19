"""Step A2a: download WISE/NEOWISE L1b W1/W2 single-exposure cutouts (600") of every frame containing the star (IRSA IBE)."""
import os, time, requests, numpy as np, psutil
from concurrent.futures import ThreadPoolExecutor
from astropy.table import Table
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
RA, DEC = 169.553735, -32.828286
P = {"allsky_4band_p1bm_frm": "allsky/4band_p1bm_frm", "allsky_2band_p1bm_frm": "postcryo/2band_p1bm_frm", "neowiser_p1bm_frm": "neowiser/p1bm_frm"}
os.makedirs("data/l1b", exist_ok=True)
jobs = []
for tab, path in P.items():
    t = Table.read(f"cover_{tab}.csv")
    for r in t:
        if int(r["band"]) not in (1, 2): continue
        sid, fn, sg = str(r["scan_id"]), int(r["frame_num"]), str(r["scangrp"])
        name = f"{sid}{fn:03d}-w{int(r['band'])}-int-1b.fits"
        url = f"https://irsa.ipac.caltech.edu/ibe/data/wise/{path}/{sg}/{sid}/{fn:03d}/{name}?center={RA},{DEC}&size=600arcsec&gzip=false"
        jobs.append((url, f"data/l1b/{tab.split('_')[0]}_{tab.split('_')[1]}_{name}"))
print(len(jobs))
s = requests.Session()
def get(j):
    url, f = j
    if os.path.exists(f): return 0
    for k in range(5):
        try:
            r = s.get(url, timeout=120)
            if r.ok and r.content[:6] == b"SIMPLE":
                open(f, "wb").write(r.content); return 1
        except Exception as e: pass
        time.sleep(3 * (k + 1))
    print("FAIL", url); return -1
with ThreadPoolExecutor(3) as ex: res = list(ex.map(get, jobs))
print("downloaded", res.count(1), "failed", res.count(-1))
