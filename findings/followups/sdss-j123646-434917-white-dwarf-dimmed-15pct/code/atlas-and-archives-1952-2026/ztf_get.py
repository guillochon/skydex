import pandas as pd,requests,os
from concurrent.futures import ThreadPoolExecutor
m=pd.read_csv("arch/ztf_meta.txt",comment="#");m["mjd"]=m.obsjd-2400000.5
m=m[(m.mjd>60690)&m.filtercode.isin(["zg","zr"])].copy();m=m.sort_values("mjd",ascending=False)
m.to_csv("ztfim_list.csv",index=False);print(len(m),(m.mjd>60853).sum(),m.infobits.gt(2**25).sum())
def g(r):
    s=str(int(r.filefracday));f=f"ztfim/{s}_{r.filtercode}_{r.field}_{r.ccdid}_{r.qid}.fits"
    if os.path.exists(f): return
    u=f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{s[:4]}/{s[4:8]}/{s[8:]}/ztf_{s}_{int(r.field):06d}_{r.filtercode}_c{int(r.ccdid):02d}_o_q{int(r.qid)}_sciimg.fits"
    for i in range(12):
        try:
            q=requests.get(u,params=dict(center="189.19559029,43.82151447deg",size="16arcmin",gzip="false"),timeout=120)
            if q.content[:6]==b"SIMPLE": open(f,"wb").write(q.content);return
            print(s,q.status_code,flush=True)
            if q.status_code!=503: return
            import time;time.sleep(20*(i+1))
        except Exception as e: print(s,str(e)[:60],flush=True)
with ThreadPoolExecutor(1) as p: list(p.map(g,[r for _,r in m.iterrows()]))
print("DONE",len(os.listdir("ztfim")))
