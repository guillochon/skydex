"""Star C in ATLAS with the slow variation removed (running 40 d mean): period search 0.05-20 d, the entry's 4.019 d, white-noise shuffles; and ATLAS against Gaia, DECam and SkyMapper in common seasons. -> c_detrended.json"""
import json,numpy as np,pandas as pd
import atlas_analyze as Z
from astropy.timeseries import LombScargle
d,_=Z.load("C_star");x=[]
for _,g in d.groupby(["F","site"]):
    e=g.duJy.values;m=np.average(g.uJy,weights=1/e**2);s=max(1,1.4826*np.median(abs((g.uJy-m)/e)));x.append(pd.DataFrame(dict(t=g.MJD,y=(g.uJy-m)/g.nf,e=e*s/g.nf)))
S=pd.concat(x).sort_values("t");S=S[abs(S.y)<4*S.e+.4];t,y,e=S.t.values,S.y.values,S.e.values;w=1/e**2
a=np.searchsorted(t,t-20);b=np.searchsorted(t,t+20);cw=np.r_[0,np.cumsum(w)];cy=np.r_[0,np.cumsum(w*y)];dt=lambda v:v-(lambda c:(c[b]-c[a])/(cw[b]-cw[a]))(np.r_[0,np.cumsum(w*v)]);z=dt(y)
f=np.arange(.05,5,1/(t.max()-t.min())/4);P=LombScargle(t,z,e).power(f,normalization="psd");i=P.argsort()[::-1][:400];top=[]
for j in i:
    if all(abs(f[j]-q[0])>.002 for q in top): top.append((f[j],P[j]))
    if len(top)==6: break
r=np.random.default_rng(1);M=[LombScargle(t,z[p],e[p]).power(f,normalization="psd").max() for p in (r.permutation(len(t)) for _ in range(20))]
n=abs(f-1/4.019)<.0006;A=LombScargle(t,z,e).model_parameters(1/4.019)
out=dict(n=len(t),top=[(round(1/a,4),round(b,1)) for a,b in top],shuffled_max=[round(min(M),1),round(max(M),1)],power_4019=round(float(P[n].max()),1),amp_4019=round(float(np.hypot(A[-1],A[-2])),4))
for amp in (.03,.05,.08): out[f"inj_{amp}_4.019"]=round(float(LombScargle(t,dt(y+amp*np.sin(2*np.pi*t/4.019+1)),e).power(f[n],normalization="psd").max()),1)
print(out)
g=pd.read_csv("gaiaep_C.csv");gt=g.g_obs_time+55197;gm=g.g_mag.median();sm=pd.read_csv("sm_star.csv");sm=sm[sm.k=="C"]
N=Z.zero(d);rows=[]
for lo,hi in [(56800,57200),(57200,57600),(57600,57950),(58000,58300),(58380,58560),(58600,58800),(58800,58880)]:
    q=(gt>=lo)&(gt<hi);h=N[(N.t>=lo)&(N.t<hi)];rows.append((lo,hi,int(q.sum()),None if not q.sum() else round(100*(10**(-.4*(g.g_mag[q]-gm).mean())-1),1),None if q.sum()<2 else round(92*g.g_mag[q].std()/q.sum()**.5,1),len(h),None if len(h)<4 else round(100*float(np.average(h.rel,weights=h.e**-2)),1)));print(rows[-1])
out["season_gaia_atlas_pct"]=rows;json.dump(out,open("c_detrended.json","w"),indent=1,default=float)
