"""Gaia DR4 epoch astrometry: single-star fit, acceleration, circular-orbit limits, dependence on brightness"""
import pandas as pd,numpy as np,json
d=pd.read_csv("dl/EPOCH_ASTROMETRY.bin")
def P(s):
    if not isinstance(s,str): return np.full(10,np.nan)
    return np.array([{"true":1.,"false":0.}.get(v.strip().lower(),np.nan if v.strip().lower() in("nan","null","") else None) if v.strip().lower() in("true","false","nan","null","") else float(v) for v in s.strip("()").split(",")])
R=[]
for r in d.itertuples():
    t,ps,z,e,u,cf=(P(getattr(r,c)) for c in("obs_time_tcb","scan_pos_angle","centroid_pos_al","centroid_pos_error_al","used_by_agis_al","colour_factor_al"));pf=P(r.parallax_factor_al) if isinstance(r.parallax_factor_al,str) else np.full(len(z),float(r.parallax_factor_al))
    if len(pf)!=len(z): pf=np.full(len(z),np.nan)
    for k in range(len(z)): R.append((r.transit_id,t[k]/1e9/86400/365.25+2010 if len(t)==len(z) else np.nan,ps[k],pf[k],z[k],e[k],u[k],cf[k],r.nu_eff_used_in_astrometry,r.g_mag))
o=pd.DataFrame(R,columns="tr t psi pf w e used cf nu g".split());print(o.describe().to_string());o=o[(o.used==1)].dropna(subset=["t","psi","pf","w","e"]);print(len(o),o.tr.nunique())
T=2017.5;s,c=np.sin(np.radians(o.psi)),np.cos(np.radians(o.psi));t=(o.t-T).values;w=o.w.values;exn=float(d.agis_source_excess_noise.iloc[0]);print("excess",exn)
g=o.groupby("tr");Tr=pd.DataFrame(dict(t=g.t.mean()-T,s=g.psi.mean().pipe(lambda x:np.sin(np.radians(x))),c=g.psi.mean().pipe(lambda x:np.cos(np.radians(x))),pf=g.pf.mean(),w=g.apply(lambda q:np.average(q.w,weights=1/q.e**2)),e=g.apply(lambda q:np.sqrt(1/(1/q.e**2).sum()))))
M5=lambda q:np.c_[q.s,q.c,q.pf,q.t*q.s,q.t*q.c]
def fit(A,y,e): W=1/e;C=np.linalg.inv((A*W[:,None]).T@(A*W[:,None]));p=C@((A*W[:,None]).T@(y*W));return p,np.sqrt(np.diag(C)),(((y-A@p)*W)**2).sum()
A=M5(Tr);y=Tr.w.values;e=Tr.e.values
for _ in range(20):
    p,se,x2=fit(A,y,np.hypot(e,getattr(fit,"j",0.)));dof=len(y)-5
    fit.j=getattr(fit,"j",0.)+(0.02 if x2>dof else 0)
j=fit.j;E=np.hypot(e,j);p,se,x2=fit(A,y,E);print("transits",len(y),"jitter",j,"chi2",x2,"dof",dof);print("5p (dra*,ddec,plx,pmra,pmdec)",p.round(3),se.round(3))
A7=np.c_[A,.5*Tr.t**2*Tr.s,.5*Tr.t**2*Tr.c];p7,s7,x7=fit(A7,y,E);print("acc",p7[5:].round(4),s7[5:].round(4),"dchi2",x2-x7)
o_={}
for Pd in np.geomspace(.3,12,60):
    a=2*np.pi*Tr.t/Pd;B=np.c_[A,np.cos(a)*Tr.s,np.sin(a)*Tr.s,np.cos(a)*Tr.c,np.sin(a)*Tr.c];q,sq,x=fit(B,y,E);o_[Pd]=(x2-x,np.sqrt((q[5:]**2).sum()/2),np.sqrt((sq[5:]**2).mean()))
k=sorted(o_.items(),key=lambda z:-z[1][0])[:4];print("best periods (yr): dchi2, amp mas, err",[(round(a,2),*np.round(b,3)) for a,b in k])
for P0 in(1,2,3,5,8,12): q=min(o_,key=lambda z:abs(z-P0));print("P",round(q,2),np.round(o_[q],3))
json.dump(dict(jitter=j,acc=p7[5:].tolist(),acc_err=s7[5:].tolist(),orb={str(round(a,3)):b for a,b in o_.items()}),open("astro.json","w"),default=float)
r=y-A@p;f=pd.Series(r/E);print("resid by epoch",[(round(2017.5+a),round(b,2)) for a,b in f.groupby(np.round(Tr.t.values)).std().items()])
