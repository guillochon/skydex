"""ZTF DR light curves (SNAD) of a blind sample of hot white dwarfs -> zt/<gaia id>.json. Usage ztfc.py N"""
import requests,os,sys,pandas as pd,numpy as np,time,json
from concurrent.futures import ThreadPoolExecutor
w=pd.read_csv("gf21.tsv",sep="\t",comment="#",skipinitialspace=True).iloc[2:];w.columns=[c.strip() for c in w];w=w.astype({c:float for c in("RA_ICRS","DE_ICRS","Gmag","TeffH","Pwd")})
w=w[(w.Pwd>.9)&w.Gmag.between(14.5,17.4)&(w.DE_ICRS>-20)].sample(frac=1,random_state=1).head(int(sys.argv[1]));os.makedirs("zt",exist_ok=True);t0=time.time()
def f(r):
    o=f"zt/{r.GaiaEDR3.strip()}.json"
    if os.path.exists(o) or time.time()-t0>1500: return
    try:
        x=requests.get("https://db.ztf.snad.space/api/v3/data/latest/circle/full/json",params=dict(ra=r.RA_ICRS,dec=r.DE_ICRS,radius_arcsec=2),timeout=60)
        if x.ok: open(o,"w").write(x.text);return 1
    except Exception as e: return repr(e)[:100]
with ThreadPoolExecutor(3) as p: R=list(p.map(f,w.itertuples()))
print(len(w),sum(r==1 for r in R),[r for r in R if isinstance(r,str)][:3],time.time()-t0)
