import pandas as pd,requests,os,io
from concurrent.futures import ThreadPoolExecutor
W=pd.read_csv("wd.csv")
def g(a):
    r,s=a;f=f"wdcut/{r.source_id}_{s}.fits"
    if os.path.exists(f): return
    for i in range(3):
        try:
            q=requests.get("https://archive.stsci.edu/cgi-bin/dss_search",params=dict(v=s,r=r.ra,d=r.dec,e="J2000",h=7,w=7,f="fits"),timeout=40)
            if q.content[:6]==b"SIMPLE": open(f,"wb").write(q.content);return
        except Exception: pass
W=W.assign(source_id=W.source_id.astype("int64"));L=[(r,s) for s in("poss1_red","poss1_blue") for r in W.itertuples()]
with ThreadPoolExecutor(8) as p: list(p.map(g,L))
print(len(W),len(os.listdir("wdcut")))
