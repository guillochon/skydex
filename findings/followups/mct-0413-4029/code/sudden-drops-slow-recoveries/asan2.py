"""MCT 0413-4029 minus the median of quiet comparison stars, camera by camera; each camera zeroed on 2018.76-2018.86 is too short, so cameras are zeroed on their own 2021.4-2022.3 season. Leave-one-out for every comparison star."""
import pandas as pd,numpy as np,warnings;warnings.simplefilter("ignore")
from asan_lib import D,L
bad={"blue7","field5","field1"};C=[c for c in D if c!="MCT" and c not in bad];w=45.
R={}
for cam in("bl","bH","bp"):
    M=pd.DataFrame({n:d[(d.band=="g")&(d.camera==cam)].assign(b=lambda q:np.floor(q.n/w)).groupby("b").m.agg(lambda x:np.median(x) if len(x)>=5 else np.nan) for n,d in D.items()});M["y"]=2000+((M.index+.5)*w+.3-2451545)/365.25
    ref=(M.y>2021.4)&(M.y<2022.35)
    M[[*D]]=M[[*D]]-M.loc[ref,[*D]].median();R[cam]=pd.DataFrame({n:M[n]-M[[c for c in C if c!=n]].median(axis=1) for n in ["MCT"]+C}).assign(y=M.y)
W=[(2017.6,2018.86),(2018.88,2019.3),(2019.5,2020.0),(2020.0,2020.35),(2020.5,2021.35),(2021.4,2022.35),(2022.45,2022.75),(2022.75,2023.35),(2023.4,2024.35),(2024.4,2025.35),(2025.4,2026.35),(2026.4,2027)]
print("windows",W)
for cam,r in R.items():
    f=lambda n:[r[n][(r.y>=a)&(r.y<b)].median() for a,b in W];q=np.array([f(c) for c in C]);print(cam,"MCT",np.round(f("MCT"),3));print("   comps sd",np.round(1.4826*np.nanmedian(abs(q-np.nanmedian(q,0)),0),3),"max",np.round(np.nanmax(q,0),3))
Z=pd.concat([r.set_index("y")["MCT"].rename(c) for c,r in R.items()],axis=1);print((Z.mean(axis=1)).round(3).to_string())
Z.assign(mean=Z.mean(axis=1)).round(4).to_csv("mct_asassn.csv")
