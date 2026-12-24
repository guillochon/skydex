"""ASAS-SN Sky Patrol V3 light curves of MCT 0413-4029, hot white dwarfs within 15 deg and ordinary stars within 0.6 deg -> as/<name>.csv"""
import requests,time,os,pandas as pd,numpy as np,re
B="https://asassn-v3.ifa.hawaii.edu/v3/";w=pd.read_csv("wdvar.csv");r0,d0=63.915916,-40.375669
w["sep"]=np.degrees(np.arccos(np.clip(np.sin(np.radians(d0))*np.sin(np.radians(w.DE_ICRS))+np.cos(np.radians(d0))*np.cos(np.radians(w.DE_ICRS))*np.cos(np.radians(w.RA_ICRS-r0)),-1,1)))
c=w[(w.sep>.01)&w.Gmag.between(15.3,16.5)&(w.Pwd>.9)&(w.vf!="VARIABLE")].sort_values("sep").head(12)
G=pd.read_csv("gaia_M.csv");x,y=(G.ra-r0).values*np.cos(np.radians(d0))*3600,(G.dec-d0).values*3600;D=np.hypot(x[:,None]-x,y[:,None]-y);np.fill_diagonal(D,1e9);g=G.g.fillna(21).values;G["cont"]=[(10**(-.4*(g-g[i])))[D[i]<30].sum() for i in range(len(G))]
f=G[(G.sep>60)&G.g.between(15.2,16.5)&(G.cont<.05)&(G.ruwe<1.4)&(G.vf!="VARIABLE")].head(9)
J=[("MCT",r0,d0)]+[(f"blue{i}",a.RA_ICRS,a.DE_ICRS) for i,a in enumerate(c.itertuples())]+[(f"field{i}",a.ra,a.dec) for i,a in enumerate(f.itertuples())]
pd.DataFrame(J,columns=["n","ra","dec"]).assign(G=[16.09]+list(c.Gmag)+list(f.g),T=[49820]+list(c.TeffH)+[0]*len(f)).to_csv("as/list.csv",index=False)
def get(u):
    for i in range(8):
        r=requests.get(u,timeout=120)
        if r.status_code!=429: return r
        time.sleep(int(r.headers.get("Retry-After",10))+1)
    return r
sid=None
for n,r,d in J:
    o=f"as/{n}.csv"
    if os.path.exists(o) and os.path.getsize(o)>5000: continue
    try:
        q=get(B+f"stars/cone?ra={r:.5f}&dec={d:.5f}&r=15").json();sid=sid or None
        if not q.get("rows"): print(n,"no star");continue
        i=q["rows"][0]["star_id"];s=q["serve_id"];y=None
        for rel in ([sid] if sid else [s,"28305b2588ce0c8f"]):
            y=get(B+f"r/{rel}/stars/{i}/lc?aperture=default&band=all&cols=lean&coverage=available&error_model=legacy&exclude_quality=0&fields=all&format=csv&rows=all")
            if y.ok: sid=rel;break
        if y.ok: open(o,"w").write(y.text)
        print(n,i,y.status_code,len(y.text),"" if y.ok else y.text[:200],flush=True)
    except Exception as e: print(n,repr(e)[:120],flush=True)
    time.sleep(1.5)
print("DONE")
