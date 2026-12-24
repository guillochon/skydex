"""DASCH DR7 cutouts of plates with a local limit deeper than LIM -> pl/<id>_<sol>.fits"""
import requests,json,base64,gzip,os,time,sys
from concurrent.futures import ThreadPoolExecutor
from dl4 import L
d=L("t");LIM=float(sys.argv[1]);T=float(sys.argv[2]);d=d[d.limiting_mag_local>LIM].drop_duplicates(["series","plate_number","solution_number"]);t0=time.time()
def g(r):
    f=f"pl/{r.series}{r.plate_number:05d}_{r.solution_number}.fits"
    if os.path.exists(f): return
    if time.time()-t0>T: return f,"later"
    for _ in range(2):
        try:
            x=requests.post("https://api.starglass.cfa.harvard.edu/public/dasch/dr7/cutout",json=dict(plate_id=f"{r.series}{r.plate_number:05d}",solution_number=int(r.solution_number),center_ra_deg=241.08788,center_dec_deg=-59.32328),timeout=60)
            if x.status_code==200: open(f,"wb").write(gzip.decompress(base64.b64decode(x.json())));return
            e=x.status_code,x.text[:100]
        except Exception as q: e=repr(q)[:80]
    return f,e
print("want",len(d));R=[x for x in ThreadPoolExecutor(3).map(g,list(d.itertuples())) if x];print(len(R),R[:5],"have",len(os.listdir("pl")))
