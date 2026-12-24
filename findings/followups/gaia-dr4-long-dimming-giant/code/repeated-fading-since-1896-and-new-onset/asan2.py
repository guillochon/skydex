"""Per-camera half-year ASAS-SN g fluxes"""
import pandas as pd,numpy as np,glob,os
def L(f): d=pd.read_csv(f,comment="#");return d[(d.quality==0)&(d.detected==1)&(d.flux>0)]
ids=[os.path.basename(f)[:-4] for f in glob.glob("as/*.csv")];D={i:L(f"as/{i}.csv") for i in ids};T="124973490";B="124973488"
bad={T,B,"124973534"};comp=[i for i in ids if i not in bad]
P={i:D[i][D[i].band=="g"].drop_duplicates(["camera","image_num"]).set_index(["camera","image_num"]) for i in ids};F=pd.DataFrame({i:P[i].flux for i in ids});J=pd.concat([P[i].bjd for i in ids]).groupby(level=[0,1]).first().reindex(F.index);F=F[F[comp].notna().sum(axis=1)>=3]
cam=pd.Series(F.index.get_level_values(0),index=F.index);M=F.groupby(cam).transform("median");z=(F[comp]/M[comp]).median(axis=1);y=2000+(J.reindex(F.index)-2451545)/365.25
for i in (T,B,"124973534",*comp):
    v=F[i]/z;print(i,"TARGET" if i==T else "")
    g=pd.DataFrame(dict(v=v,y=y,c=cam)).dropna();g["h"]=(g.y).astype(int)
    t=g.pivot_table(index="h",columns="c",values="v",aggfunc="median");n=g.pivot_table(index="h",columns="c",values="v",aggfunc="size");print(t.where(n>=8).round(2).to_string())
g=pd.DataFrame(dict(v=F[T]/z,b=F[B]/z,y=y,c=cam)).dropna();g["r"]=g.v-g.groupby("c").v.transform("median");g=g[g.y>2018.3]
g["q"]=(g.y*4).astype(int)/4;print(g.groupby("q").agg(n=("v","size"),v=("v","median"),b=("b","median")).round(3).to_string())
