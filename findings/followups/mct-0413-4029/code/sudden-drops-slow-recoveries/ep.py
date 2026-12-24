"""Gaia DR4 epoch photometry, one source per request, for variable hot white dwarfs (DR3 variable flag or scatter > 0.025 mag; P_WD>0.9, G 14-17.3) -> ep/<id>.csv"""
import pandas as pd,requests,os,time
from concurrent.futures import ThreadPoolExecutor
w=pd.read_csv("wdvar.csv");w=w[(w.Pwd>.9)&w.Gmag.between(14,17.3)&((w.vf=="VARIABLE")|(w.amp>.025))].sort_values(["vf","amp"],ascending=[False,False]);os.makedirs("ep",exist_ok=True);print(len(w),flush=True)
def f(s):
    o=f"ep/{s}.csv"
    if os.path.exists(o): return
    for a in range(3):
        t=time.time()
        try:
            r=requests.get("https://gea.esac.esa.int/data-server/data",params=dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=f"Gaia DR4 {s}",DATA_STRUCTURE="DATAMODEL_GAIA",FORMAT="csv",RELEASE="Gaia DR4"),timeout=200)
            if r.ok and r.content[:8]==b"solution": open(o,"wb").write(r.content);print(s,round(time.time()-t),flush=True);return
            print(s,r.status_code,r.text[:100],flush=True)
        except Exception as e: print(s,repr(e)[:80],flush=True)
with ThreadPoolExecutor(5) as p: list(p.map(f,w.source_id))
print("DONE")
