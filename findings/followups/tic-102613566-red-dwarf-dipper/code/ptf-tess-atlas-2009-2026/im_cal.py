"""Ensemble calibration of forced photometry on cutouts. usage: im_cal.py ptf|ztf
Zero point per frame = median offset of bright isolated field stars from their own medians; star and control stars (isolated, 16.6<G<18.1) get the same treatment. Writes <survey>_frames.csv and <survey>_nightly.csv (star), <survey>_ctrl.csv (controls)."""
import sys,numpy as np,pandas as pd
from astropy.time import Time
S=sys.argv[1];SID=490716751059021056
A=pd.read_csv(S+"_raw.csv");A=A[(A["cov"]>.95)&A.iso|(A.sid==SID)&(A["cov"]>.9)];A["grp"]=A.band+"_"+A.field.astype(str)+"_"+A.ccd.astype(str)
out=[];ctl=[]
for (gr),B in A.groupby("grp"):
    if B.mjd.nunique()<(6 if S=='ztf' else 8):print("skip",gr,B.mjd.nunique());continue
    b=B.band.iloc[0];P=B.pivot_table(index="mjd",columns="sid",values="flux");E=B.pivot_table(index="mjd",columns="sid",values="err")
    g=B.groupby("sid").g.first();v=B.groupby("sid").vf.first();cal=[s for s in P if 14.2<g[s]<17 and v[s]!="VARIABLE" and P[s].notna().mean()>.6 and s!=SID]
    if len(cal)<5:print("few cal",gr,len(cal));continue
    M=-2.5*np.log10(P[cal].where(P[cal]>0));z=M.median(axis=1)*0
    for _ in range(8):ref=M.sub(z,axis=0).median();r=M.sub(ref,axis=1);z=r.median(axis=1)
    rs=r.sub(z,axis=0);good=rs.abs().median()*1.4826<.06;rs=rs.loc[:,good];zn=1.4826*rs.abs().median(axis=1)/np.sqrt(rs.notna().sum(axis=1));fs=1.4826*rs.abs().median(axis=1)
    fz=10**(.4*z);info=B.groupby("mjd")[["fwhm","npsf","off","edge","moon"]].first()
    # rel flux
    def rel(s):
        f=P[s]*fz;e=E[s]*fz;q=e<3*e.median();m=np.nanmedian(f[q]);d=pd.DataFrame(dict(rel=f/m,err=np.hypot(e/m,np.hypot(zn,.01)*(f/m).clip(lower=.1)),med=m)).dropna();return d.join(info).join(z.rename("zp")).join(fs.rename("fscat"))
    if SID in P:
        d=rel(SID).reset_index();d["grp"]=gr;d["band"]=b;out.append(d)
    lim=(16.6,18.1)
    for s in P:
        if s!=SID and lim[0]<g[s]<lim[1] and P[s].notna().sum()>.6*len(P) and v[s]!="VARIABLE":
            d=rel(s).reset_index();d["grp"]=gr;d["band"]=b;d["sid"]=s;d["g"]=g[s];ctl.append(d)
O=pd.concat(out);C=pd.concat(ctl);
Q=lambda d:d[(d.fscat<.06)&(d.npsf>=6)&(d.err<.25*np.maximum(d.rel,.5))]
print("frames",len(O),"->",len(Q(O)),O.groupby("grp").size().to_dict());O.to_csv(S+"_frames.csv",index=False);O,C=Q(O),Q(C)
def night(d,keys):
    d=d.assign(n=np.floor(d.mjd-.2).astype(int),w=1/d.err**2);d["wr"]=d.w*d.rel;d["wm"]=d.w*d.mjd
    N=d.groupby(keys+["band","n"]).agg(w=("w","sum"),wr=("wr","sum"),wm=("wm","sum"),k=("w","size"),fwhm=("fwhm","median"),lo=("rel","min"),hi=("rel","max")).reset_index();N["rel"]=N.wr/N.w;N["mjd"]=N.wm/N.w;N["err"]=N.w**-.5;return N.drop(columns=["w","wr","wm"])
N=night(O,[]);K=night(C,["sid"])
for b in N.band.unique():
    n=N[N.band==b];k=K[K.band==b];sc=lambda v:1.4826*np.median(abs(v-np.median(v)));N.loc[N.band==b,"rel"]/=n.rel.median()
    ks=k.groupby("sid").rel.agg(sc);print(b,"nights",len(n),"star scatter",round(sc(n.rel),3),"median err",round(n.err.median(),3),"controls",len(ks),"scatter",ks.median().round(3),"control nights",len(k),"rel<.85:",int((k.rel<.85).sum()),"rel<.8",int((k.rel<.8).sum()),"sig&<.85",int(((k.rel<.85)&((1-k.rel)/k.err>4)).sum()))
N["dmag"]=-2.5*np.log10(N.rel.clip(lower=.01));N["sig"]=(1-N.rel)/N.err;N["date"]=[Time(t,format="mjd").iso[:10] for t in N.mjd]
N=N.sort_values("mjd");N.to_csv(S+"_nightly.csv",index=False);K.to_csv(S+"_ctrl.csv",index=False)
print(N[(N.rel<.87)&(N.sig>3)][["date","mjd","band","rel","err","dmag","sig","k","fwhm","lo","hi"]].round(3).to_string())
