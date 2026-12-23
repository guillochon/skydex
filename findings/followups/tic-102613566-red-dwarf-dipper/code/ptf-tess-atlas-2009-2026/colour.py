"""Same-night colours of the dips from image apertures: loss in g against loss in r (extinction ratio A_g/A_r; interstellar dust with R_V=3.1 gives about 1.4 for Pan-STARRS-like g and r, Schlafly & Finkbeiner 2011)."""
import pandas as pd,numpy as np,json
F=pd.read_csv("ztf_frames.csv");F=F[F.band.isin(["zg","zr"])&(F.fscat<.06)];F["n"]=np.floor(F.mjd-.05).astype(int);med=F[abs(F.rel-1)<.2].groupby("band").rel.median();F["rel"]/=F.band.map(med)
o=[]
for n,g in F.groupby("n"):
    v={}
    for b,x in g.groupby("band"):w=1/x.err**2;v[b]=((w*x.rel).sum()/w.sum(),w.sum()**-.5,np.average(x.mjd,weights=w),len(x))
    if len(v)==2 and v["zr"][0]<.88:
        r,er,tr,kr=v["zr"];q,eq,tq,kq=v["zg"];Ar,Ag=-2.5*np.log10(r),-2.5*np.log10(q);sr,sg=1.0857*np.hypot(er,.01)/r,1.0857*np.hypot(eq,.01)/q;R=Ag/Ar;o.append(dict(mjd=tr,dt_h=(tq-tr)*24,r=r,g=q,Ar=Ar,sAr=sr,Ag=Ag,sAg=sg,ratio=R,sratio=abs(R)*np.hypot(sg/Ag,sr/Ar),kr=kr,kg=kq))
T=pd.DataFrame(o);print(T.round(3).to_string());T.to_csv("colours.csv",index=False)
for nm,s in (("all",T),("Dec 2019",T[T.mjd.between(58820,58836)]),("shallow",T[~T.mjd.between(58820,58836)])):
    w=1/(s.sAg**2+(1.2*s.sAr)**2);R=(w*s.Ag*s.Ar).sum()/(w*s.Ar**2).sum();e=(w*s.Ar**2).sum()**-.5;print(nm,len(s),"A_g/A_r = %.2f +- %.2f"%(R,e),"chi2",round((w*(s.Ag-R*s.Ar)**2).sum(),1))
