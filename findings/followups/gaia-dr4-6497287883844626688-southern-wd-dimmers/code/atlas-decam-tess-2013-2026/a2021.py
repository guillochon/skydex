"""Is star A faint on 2021-06-11? Average of g,r,i change (15 s frames against each star's own 90 s DES level), star A against all field stars measured in all three bands."""
import pandas as pd,numpy as np
from relcal import relcal
D=pd.read_csv("dc_all.csv");D=D[D.k=="A"];r={}
for b in "gri":
    g=D[D.band==b].copy();q=g[(g.mjd<58127)|(g.mjd>59300)]
    X,F=relcal(q,lambda t:t<58127,floor=.005,span=2.4);ref=F[F.mjd<58127].assign(v=lambda d:d.m).copy()
    F=F.copy();F["c"]=F.d;base=F[F.mjd<58127].groupby("sid").c.mean();new=F[F.mjd>59300].set_index("sid");z=(new.c-base).dropna();z=z-z.median();r[b]=pd.DataFrame(dict(z=z,g=new.g.reindex(z.index),col=(new.bp-new.rp).reindex(z.index),me=new.me.reindex(z.index)))
    s=X[X.mjd>59300].iloc[0];print(b,"star A dm",round(s.dm,3),"+-",round(s.e,3),"quiet frames",(X.mjd<58127).sum(),"quiet scatter",round(X[X.mjd<58127].dm.std(),3))
j=r["g"].join(r["r"],lsuffix="_g",rsuffix="_r").join(r["i"].add_suffix("_i")).dropna();j["mean"]=(j.z_g+j.z_r+j.z_i)/3;k=j[(j.g_g>17.3)&(j.g_g<19.2)];print("comparison stars",len(k),"mean-of-3 scatter",round(k["mean"].std(),3),"max",round(k["mean"].max(),3));print(k.sort_values("mean").tail(5).round(3).to_string());print("trend with colour",np.polyfit(k.col_g,k["mean"],1).round(3))
