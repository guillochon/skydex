"""ATLAS difference-image forced photometry: clean, set the zero level per site and filter, combine by night, search windows of 1 to 120 d for dips; same on comparison stars and blank ring positions.
-> atlas_results.json, atlas_nights.csv"""
import glob,json,os,numpy as np,pandas as pd
T=pd.read_csv("targets.csv").set_index("name");DUR=(1,3,7,20,30,60,120);STEP=1.0;MINN=dict({1:1,3:2,7:3})
ab=lambda m:10**(-.4*(m-23.9))
# normal flux, uJy, in c and o. White dwarfs: from G with the offsets of star A (DES g 18.447 r 18.607 i 18.811, G 18.468)
def flux(n):
    if n[2:]=="star" or "ring" in n: G=T.g[n[0]+"_star"];return dict(c=ab(G+.06),o=ab(G+.22))
    G,c=T.g[n],T.bp_rp[n];return dict(c=ab(G+.12*c),o=ab(G-.12-.12*(c-.8)))
def load(n):
    d=pd.read_csv(f"lc/{n}_diff.csv",sep=r"\s+");d.columns=[c.lstrip("#") for c in d.columns];raw=len(d);d["site"]=d.Obs.str[:2];F=flux(n);bl=n[0]=="B"
    d=d[(d.err==0)&(d.duJy>0)&(d.duJy<60)&d.F.isin(["o","c"])&(d.mag5sig>17.8)&(d["chi/N"]<(40 if bl else 4))].copy();d["nf"]=d.F.map(F);return d,raw
def zero(d,floor=.03):
    d=d.copy();d["rel"]=np.nan;d["e"]=np.nan
    for _,g in d.groupby(["F","site"]):
        x=g.uJy.values;e=g.duJy.values;k=np.ones(len(g),bool)
        for _ in range(6): w=1/e[k]**2;m=np.average(x[k],weights=w);r=(x-m)/e;s=max(1,1.4826*np.median(abs(r[k])));k=abs(r)<4*s
        d.loc[g.index,"rel"]=(x-m)/g.nf;d.loc[g.index,"e"]=e*s/g.nf
    d=d[abs(d.rel)<5*d.e+.8].copy();d["n"]=np.floor(d.MJD-np.where(d.site=="04",.5,-.0)*0+.0).astype(int);d["w"]=1/d.e**2;d["wr"]=d.w*d.rel
    g=d.groupby(["n","site"]);N=pd.DataFrame(dict(t=g.MJD.mean(),rel=g.wr.sum()/g.w.sum(),e=np.sqrt(1/g.w.sum()+floor**2),nexp=g.size(),site=g.site.first())).reset_index(drop=True)
    return N.sort_values("t").reset_index(drop=True)
def windows(t,y,e):
    o={};w=1/e**2;cw=np.r_[0,np.cumsum(w)];cy=np.r_[0,np.cumsum(w*y)]
    for D in DUR:
        s=np.arange(t.min()-D+1,t.max(),min(STEP,D/2));a=np.searchsorted(t,s);b=np.searchsorted(t,s+D);ok=(b-a)>=MINN.get(D,4);s,a,b=s[ok],a[ok],b[ok];W=cw[b]-cw[a];o[D]=(s,(cy[b]-cy[a])/W,W**-.5,b-a)
    return o
def best(W,sign=1):
    r=[9,None]
    for D,(s,m,e,n) in W.items():
        if len(s):
            z=sign*m/e;i=int(z.argmin())
            if z[i]<r[0]: r=[round(float(z[i]),2),(D,round(float(s[i]),1),round(float(m[i]),3),round(float(e[i]),3),int(n[i]))]
    return r
if __name__=="__main__":
    R={};A=[]
    for n in [x for x in T.index if os.path.exists(f"lc/{x}_diff.csv")]:
        d,raw=load(n);N=zero(d);W=windows(N.t.values,N.rel.values,N.e.values);y=((N.t-59580)//365.25).astype(int)
        R[n]=dict(raw=raw,clean=len(d),nights=len(N),mjd=[round(N.t.min(),2),round(N.t.max(),2)],night_scatter=round(1.4826*np.median(abs(N.rel-N.rel.median())),3),median_err=round(N.e.median(),3),red=round(float(np.sqrt(np.mean((N.rel/N.e)**2))),2),deepest=best(W),brightest=best(W,-1),by_year={int(2022+k):[round(float(np.average(g.rel,weights=g.e**-2)),3),round(float((g.e**-2).sum()**-.5),3),len(g)] for k,g in N.groupby(y)})
        print(n,{k:v for k,v in R[n].items()});A.append(N.assign(name=n))
    json.dump(R,open("atlas_results.json","w"),indent=1,default=float);pd.concat(A).round(4).to_csv("atlas_nights.csv",index=False)
