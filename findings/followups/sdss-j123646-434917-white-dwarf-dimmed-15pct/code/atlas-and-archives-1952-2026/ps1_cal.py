"""Ensemble calibration of ps1_raw.csv: per-star reference flux from the epochs when the star was normal (2010 to March 2011, 2013.0+), per-frame zero point from bright field stars; comparison stars get leave-one-out treatment."""
import pandas as pd,numpy as np
from forced import SID
A=pd.read_csv("ps1_raw.csv");A=A[A["cov"]>.6].copy();A["m"]=-2.5*np.log10(A.flux.where(A.flux>0));A["em"]=1.0857*A.err/A.flux
A["night"]=A.mjd.astype(int);rows=[];chk=[]
QUIET=lambda m:(m<55640)|(m>56290)
for b,B in A.groupby("band"):
    zp={};cat=B[(B.iso)&(B.sid!=SID)&(B.vf!="VARIABLE")&(B["cov"]>.95)]
    ref=cat[cat.g.between(15,18.7)].groupby("sid").m.median()
    for it in range(15):
        c=cat[cat.sid.isin(ref.index)&cat.g.between(15,18.7)&(cat.em<.05)].copy();c["d"]=c.m-c.sid.map(ref);zp=c.groupby("file").d.median()
        c["m0"]=c.m-c.file.map(zp);ref=c[QUIET(c.mjd)].groupby("sid").m0.median()
    c["r"]=c.m0-c.sid.map(ref)
    nz=c.groupby("file").r.agg(lambda v:1.4826*np.median(abs(v))/np.sqrt(len(v)));nn=c.groupby("file").size()
    B["f0"]=B.flux*10**(.4*B.file.map(zp));B["e0"]=B.err*10**(.4*B.file.map(zp))
    def ratio(s,mjdnight):
        q=s[QUIET(s.mjd)&(s.night!=mjdnight)&(s["cov"]>.95)];w=1/(q.e0**2+(.02*q.f0)**2);return (w*q.f0).sum()/w.sum(),1/np.sqrt(w.sum()),q.night.nunique()
    def nightly(s):
        o=[]
        for n,g in s.groupby("night"):
            r,er,k=ratio(s,n)
            if k<2 or r<=0: continue
            w=1/g.e0**2;f=(w*g.f0).sum()/w.sum();e=np.hypot(1/np.sqrt(w.sum()),g.file.map(nz).max()*f);
            o.append(dict(night=n,mjd=g.mjd.mean(),band=b,n=len(g),rel=f/r,err=np.hypot(e/r,er/r*f/r),refnights=k,covmin=g["cov"].min()))
        return o
    for x in nightly(B[B.sid==SID]): rows.append(x)
    st=B[B.sid==SID];fstar=st[QUIET(st.mjd)].f0.median()
    for sid,s in B[(B.sid!=SID)&B.iso&(B.vf!="VARIABLE")].groupby("sid"):
        f=s[QUIET(s.mjd)].f0.median()
        if f/fstar>.6 and f/fstar<1.8:
            for x in nightly(s[s["cov"]>.95]): chk.append(dict(x,sid=sid))
R=pd.DataFrame(rows).sort_values("mjd");C=pd.DataFrame(chk);C["z"]=(C.rel-1)/C.err
q=C.groupby(["band","night"]).agg(nc=("rel","size"),cmed=("rel","median"),csd=("rel",lambda v:1.4826*np.median(abs(v-v.median()))),zsd=("z",lambda v:1.4826*np.median(abs(v)))).reset_index()
R=R.merge(q,on=["band","night"],how="left")
from astropy.time import Time
R["date"]=[Time(m,format="mjd").iso[:10] for m in R.mjd];R["dmag"]=-2.5*np.log10(R.rel);R["sig"]=(R.rel-1)/R.err
print(R[["date","mjd","band","n","rel","err","dmag","sig","covmin","refnights","nc","cmed","csd","zsd"]].round(3).to_string())
print("comparison normalised scatter by band",C.groupby("band").z.agg(lambda v:1.4826*np.median(abs(v))).round(2).to_dict())
R.to_csv("ps1_star.csv",index=False);C.to_csv("ps1_comps.csv",index=False)
