"""Is the 2025 ASAS-SN step a reference change? Look at more blended stars: stars within 25'' of a bright one and non-variable, from the same cone."""
import requests,pandas as pd,numpy as np,time,os
from concurrent.futures import ThreadPoolExecutor
G=pd.read_csv("gaia_cone.csv");G["c"]=G.bp-G.rp
# geometry-like controls: G 14.9-15.6 star with a G<14.3 star at 7-11"
o=[]
for r in G[G.g.between(14.9,15.7)&(G.sep>40)&(G.sep<700)].itertuples():
    d=np.hypot((G.ra-r.ra)*.51,G.dec-r.dec)*3600
    if ((d>6)&(d<13)&(G.g.between(13,14.4))).any(): o.append((r.sep,r.g,r.ra,r.dec))
o=sorted(o)[:8];print(len(o))
B="https://asassn-v3.ifa.hawaii.edu/v3/stars/";P='/lc?aperture=default&band=g&cols=lean&coverage=available&error_model=legacy&exclude_quality=0&fields=all&format=csv&rows=all'
os.makedirs("as2",exist_ok=True)
def f(z):
    try:
        s=requests.get(B+f"cone?ra={z[2]}&dec={z[3]}&r=4",timeout=30).json()["rows"][0]["star_id"];p=f"as2/{s}.csv"
        if not os.path.exists(p): open(p,"w").write(requests.get(B+str(s)+P,timeout=50).text)
        d=pd.read_csv(p,comment="#");d=d[(d.quality==0)&(d.detected==1)&(d.flux>0)];y=2000+(d.bjd-2451545)/365.25;m=d.groupby("camera").flux.transform("median");x=d.flux
        a=x[(y>2022.9)&(y<2024.65)].groupby(d.camera).median();b=x[y>2024.95].groupby(d.camera).median();return z[0],z[1],s,"before",a.round(3).to_dict(),"change",(b-a).round(3).to_dict()
    except Exception as e: return z[:2],repr(e)[:80]
for x in ThreadPoolExecutor(3).map(f,o): print(x)
