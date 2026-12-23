"""Inject box dips into the star's own single exposures, before the zero level is set, and repeat the search. Recovered = the deepest window overlapping the dip is below the threshold set by the comparison stars."""
import json,numpy as np,pandas as pd,sys
from multiprocessing import Pool
import atlas_analyze as A
A.NORM=A.STAR;D0,_=A.load("star")
RANGES=dict(pre2018=(57365,58285),y2019_2025=(58447,60853),since_mid2025=(60853,61397))
DEPTHS=(.10,.15,.20,.30,.45);DURS=(20,43,90,135)
def zfast(d):
    d=d.copy();k=d.groupby(["F","P"]).ngroup().values;x=d.uJy.values;e=d.duJy.values;rel=np.empty(len(d));er=np.empty(len(d));q0=~((d.MJD.values>A.EVENT[0])&(d.MJD.values<A.EVENT[1]))
    for g in np.unique(k):
        i=k==g;j=np.where(i&q0)[0];kk=np.ones(len(j),bool)
        for _ in range(6): w=1/e[j]**2;m=(x[j][kk]*w[kk]).sum()/w[kk].sum();r=(x[j]-m)/e[j];s=1.4826*np.median(abs(r[kk]));kk=abs(r)<4*s
        rel[i]=x[i]-m;er[i]=e[i]*max(1,s)
    nf=d.F.map(A.STAR).values;rel/=nf;er/=nf;ok=abs(rel)<5*er+.5;n=(np.floor(d.MJD.values-.2).astype(int)*2+(d.F.values=="o"))[ok];u,inv=np.unique(n,return_inverse=True);w=1/er[ok]**2;W=np.bincount(inv,w)
    t=np.bincount(inv,d.MJD.values[ok])/np.bincount(inv);y=np.bincount(inv,w*rel[ok])/W;o=np.argsort(t);return t[o],y[o],W[o]**-.5
def trial(a):
    dep,dur,lo,hi,thr,seed=a;r=np.random.default_rng(seed);hit=0;hs=0;ns=0;NT=250
    mj=D0.MJD.values
    for _ in range(NT):
        s=r.uniform(lo,hi-dur);d=D0.copy();m=(mj>s)&(mj<s+dur);d["uJy"]=d.uJy.values-m*dep*d.F.map(A.STAR).values
        W=A.windows(*zfast(d));z=min((np.min((v[1]/v[2])[(v[0]+D>s)&(v[0]<s+dur)],initial=9) for D,v in W.items()));h=z<thr;hit+=h
        n=len(np.unique(np.floor(mj[m])));
        if n>=max(4,.15*dur): ns+=1;hs+=h
    return dep,dur,lo,hit/NT,(hs/ns if ns else None),ns
if __name__=="__main__":
    R=json.load(open("atlas_results.json"));thr=min(v["deepest_outside"][0] for k,v in R["targets"].items() if k.startswith("comp"));print("threshold",round(thr,2))
    J=[(d,t,lo,hi,thr,hash((d,t,lo))%2**31) for d in DEPTHS for t in DURS for lo,hi in RANGES.values()]
    with Pool(6) as p: O=p.map(trial,J,chunksize=1)
    T=pd.DataFrame(O,columns=["depth","days","lo","recovered_any_time","recovered_well_sampled","n_ws"]);T["range"]=T.lo.map({v[0]:k for k,v in RANGES.items()});print(T.pivot_table(index=["range","depth"],columns="days",values=["recovered_any_time","recovered_well_sampled"]).round(2).to_string());T.to_csv("atlas_injections.csv",index=False)
