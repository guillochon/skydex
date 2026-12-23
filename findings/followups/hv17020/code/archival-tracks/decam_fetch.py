"""Fetch the one DECam CCD (primary header + image extension) holding the prediction.   python decam_fetch.py decam_ccds.csv OUTDIR"""
import csv, os, sys, time, requests, concurrent.futures as cf
D = sys.argv[2]; os.makedirs(D, exist_ok=True)
R = [r for r in csv.DictReader(open(sys.argv[1])) if r["status"] == "on CCD"]
def job(r):
    p = f"{D}/{r['file'].split('_ooi')[0]}.fits"
    if os.path.exists(p): return 1
    for k in range(4):
        try:
            q = requests.get(f"https://astroarchive.noirlab.edu/api/retrieve/{r['md5']}/?hdus=0,{r['hdu']}", timeout=200, headers={"User-Agent": "precovery-script"})
            if q.ok and q.content.startswith(b"SIMPLE") and len(q.content) % 2880 == 0:
                open(p + ".part", "wb").write(q.content); os.replace(p + ".part", p); return 1
        except Exception: pass
        time.sleep(4)
    print("failed", r["file"], flush=True); return 0
with cf.ThreadPoolExecutor(6) as ex: print(sum(ex.map(job, R)), "of", len(R))
