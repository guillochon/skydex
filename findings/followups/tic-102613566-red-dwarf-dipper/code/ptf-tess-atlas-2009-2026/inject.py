"""Injected dips: boxes of given depth and duration at random times added to the star's own nightly PTF R, ZTF r and ATLAS o series; recovered if the detection rule (>=12% at >=5 sigma on one night) is met. Also: chance that a dip of each length is observed at all (any night inside it)."""
import numpy as np,pandas as pd
rng=np.random.default_rng(7);S=pd.read_csv("star_all.csv");R=[]
E=dict(PTF=("PTF",["r"],55378,56307),ZTF_ATLAS_2018_26=("both",["r","o"],58216,61397),ATLAS_2015_18=("ATLAS",["o"],57320,58216))
for nm,(sv,b,a,z) in E.items():
    d=S[S.band.isin(b)&S.mjd.between(a,z)&~S.dip&(S.survey.isin(["ZTF","ATLAS"]) if sv=="both" else S.survey==sv)].sort_values("mjd");t,l,e=d.mjd.values,d.loss.values,d.err.values
    for D in(.1,1,3,10):
        x=rng.uniform(a,z-D,20000);i=np.searchsorted(t,x);j=np.searchsorted(t,x+D);seen=j>i
        for dep in(.15,.20,.30,.50):
            ok=(l*(1-dep)+dep>.12)&((l*(1-dep)+dep)/e>=5);c=np.r_[0,np.cumsum(ok)];rec=c[j]-c[i]>0;R.append(dict(range=nm,days=D,depth=dep,observed=seen.mean(),recovered=rec.mean(),recovered_if_observed=rec[seen].mean()))
T=pd.DataFrame(R).round(3);T.to_csv("injections.csv",index=False);print(T.pivot_table(index=["range","days"],columns="depth",values=["recovered","recovered_if_observed"]).round(2).to_string());print(T.groupby(["range","days"])["observed"].agg("first"))
# duty cycle: fraction of red-band nights in a dip
for nm,(sv,b,a,z) in E.items():
    d=S[S.band.isin(b)&S.mjd.between(a,z)&(S.survey.isin(["ZTF","ATLAS"]) if sv=="both" else S.survey==sv)];n=d.assign(n=d.mjd.astype(int)).groupby("n").dip.any();m=n[~((n.index>=58820)&(n.index<=58836))];print(nm,"nights",len(n),"dip nights",int(n.sum()),"without Dec 2019:",len(m),int(m.sum()),round(m.mean()*100,2),"%")
