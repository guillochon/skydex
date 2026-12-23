"""ATLAS difference-image photometry: clean, set the zero level per filter and reference period, nightly means, dip search in 1-, 5- and 12-day windows, same for comparison stars, stars beside bright stars and empty positions beside the G=10.8 neighbour.
Fluxes are divided by each star's normal ATLAS flux: for the star, the median of its reduced-image flux (o) and Pan-STARRS g,r (c); for comparisons, Gaia G with a colour term."""
import os,json,numpy as np,pandas as pd
from astropy.time import Time
T=pd.read_csv("targets.csv").set_index("name");REF=(58417,58882);DUR=(1,5,12)
MASK=[(58819,58835.5)]                     # December 2019 left out of the star's zero level
ab=lambda m:10**(-.4*(m-23.9))
def norm(n):
    if n=="star" or n.startswith("ring"):return dict(o=453.,c=ab((19.33+18.12)/2))
    g,c=T.g[n],T.bp_rp[n];return dict(c=ab(g+.10+.28*(c-1)),o=ab(g-.12-.16*(c-1)))   # rough: only scales the fraction
def load(n,mode="diff"):
    d=pd.read_csv(f"lc/{n}_{mode}.csv",sep=r"\s+");d.columns=[c.lstrip("#") for c in d.columns]
    return d[(d.err==0)&(d.duJy>0)&(d.duJy<70)&(d["chi/N"]<6)&d.F.isin(["o","c"])&(d.mag5sig>17.8)&(d.maj<5.2)].copy()
def nightly(d,NF,mask=()):
    d=d.copy();d["P"]=np.searchsorted(REF,d.MJD);d["rel"]=np.nan;d["e"]=np.nan
    for _,g in d.groupby(["F","P"]):
        q=g
        for a,b in mask:q=q[(q.MJD<a)|(q.MJD>b)]
        x=q.uJy.values;w=1/(q.duJy.values**2+100);k=np.ones(len(q),bool)
        for _ in range(8):m=np.average(x[k],weights=w[k]);r=(x-m)*np.sqrt(w);s=1.4826*np.median(abs(r[k]-np.median(r[k])));k=abs(r)<4*s
        d.loc[g.index,"rel"]=(g.uJy-m)/NF[g.F.iloc[0]];d.loc[g.index,"e"]=np.sqrt(g.duJy**2+100)*max(1,s)/NF[g.F.iloc[0]]
    d["n"]=np.floor(d.MJD-.2).astype(int);o=[]
    for (n,F),g in d.groupby(["n","F"]):
        w=1/g.e**2;r=g.rel.values
        if len(g)>=3:                       # clip single bad exposures
            k=abs(r-np.median(r))<4*g.e.values
            if k.sum()>=2:g=g[k];w=w[k];r=r[k]
        m=np.average(r,weights=w);e=w.sum()**-.5
        if len(g)>1:e*=max(1,np.sqrt((w*(r-m)**2).sum()/(len(g)-1)))
        o.append((n,F,np.average(g.MJD,weights=w),m,np.hypot(e,.015),len(g)))
    return pd.DataFrame(o,columns=["n","F","mjd","rel","e","k"]).sort_values("mjd").reset_index(drop=True)
def windows(N,D):
    t,y,w=N.mjd.values,N.rel.values,1/N.e.values**2;k=N.k.values
    a=np.arange(len(t));b=np.searchsorted(t,t+D);cw,cy,ck=(np.r_[0,np.cumsum(v)] for v in(w,w*y,k));W=cw[b]-cw[a];return t,(cy[b]-cy[a])/W,W**-.5,ck[b]-ck[a],b
def dips(N,depth=.12,nsig=5):
    q=N[(N.rel<-depth)&(N.rel/N.e<-nsig)&(N.k>=3)];return q
if __name__=="__main__":
    R={};A=[]
    for n in T.index:
        if not os.path.exists(f"lc/{n}_diff.csv"):continue
        d=load(n);NF=norm(n);N=nightly(d,NF,MASK if n=="star" else ());N["name"]=n;A.append(N);q=dips(N)
        r=dict(exposures=len(d),nights=int(N.n.nunique()),mjd=[float(d.MJD.min()),float(d.MJD.max())],sc_o=float(1.4826*np.median(abs(N.rel[N.F=="o"]))),sc_c=float(1.4826*np.median(abs(N.rel[N.F=="c"]))),low_nights=len(q))
        for D in DUR:
            t,m,e,k,_=windows(N,D);ok=k>=3;z=(m/e)[ok]
            if n=="star":ok2=ok&((t+D<MASK[0][0])|(t>MASK[0][1]));z=(m/e)[ok2]
            r[f"deepest_{D}d_sigma"]=float(z.min())
        R[n]=r;print(n,{k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items() if k!="mjd"})
        if len(q):print(q.assign(date=[Time(t,format="mjd").iso[:10] for t in q.mjd])[["date","mjd","F","rel","e","k"]].round(3).to_string(index=False))
    pd.concat(A).to_csv("atlas_nights.csv",index=False);json.dump(R,open("atlas_results.json","w"),indent=1)
    s=A[0];print(s[s.mjd.between(58805,58850)|s.mjd.between(58755,58790)][["mjd","F","rel","e","k"]].round(3).to_string(index=False))
