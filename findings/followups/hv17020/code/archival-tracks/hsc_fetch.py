"""Download the CORR CCDs listed as "on CCD" (registered HSC-SSP PDR3 users; files are not redistributed).  python hsc_fetch.py hsc_ccds.csv OUTDIR"""
import csv, os, sys, concurrent.futures as cf
import hsc_archive as H
D = sys.argv[2]; os.makedirs(D, exist_ok=True)
R = [r for r in csv.DictReader(open(sys.argv[1])) if r["status"] == "on CCD" and float(r["exptime"]) > 60]
def job(r):
    p = f"{D}/{r['visit']}.fits"
    if os.path.exists(p): return 1
    for k in range(3):
        try:
            q = H.get(r["url"], timeout=280)
            if q.ok and len(q.content) == int(q.headers["Content-Length"]): open(p + ".part", "wb").write(q.content); os.replace(p + ".part", p); return 1
        except Exception as e: print(r["visit"], repr(e)[:80], flush=True)
    return 0
with cf.ThreadPoolExecutor(4) as ex: print(sum(ex.map(job, R)), "of", len(R))
