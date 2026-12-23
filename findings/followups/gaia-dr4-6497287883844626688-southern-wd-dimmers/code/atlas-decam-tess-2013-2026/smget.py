"""SkyMapper DR4 0.17-degree cutouts and masks for g,r,i,z frames -> sm/<X>_<id>_<band>.fits (skips what exists). usage: smget.py X"""
import sys,os,re,requests,pandas as pd,time
from concurrent.futures import ThreadPoolExecutor
k=sys.argv[1];d=pd.read_csv(f"smss_{k}.csv");os.makedirs("sm",exist_ok=True)
d=d[d.band.isin(list("griz"))|((d.band=="v")&(d.exptime>=100))]
def g(a):
    u,f=a
    if os.path.exists(f): return
    u=re.sub(r"size=[\d.,]+","size=0.17,0.17",u)
    for i in range(3):
        try:
            r=requests.get(u,timeout=50)
            if r.ok and r.content[:6]==b"SIMPLE": open(f,"wb").write(r.content);return
        except Exception as e: pass
        time.sleep(2)
    return "FAIL "+f
J=[(r.get_fits,f"sm/{k}_{r.unique_image_id}_{r.band}.fits") for r in d.itertuples()]+[(r.get_mask,f"sm/{k}_{r.unique_image_id}_{r.band}.mask.fits") for r in d.itertuples()]
with ThreadPoolExecutor(4) as p: print([x for x in p.map(g,J) if x])
