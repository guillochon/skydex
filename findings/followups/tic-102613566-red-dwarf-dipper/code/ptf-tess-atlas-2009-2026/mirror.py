"""Mirror test: how often does the same rule fire upwards (star too bright), for the star and the comparison stars? Then the exposures of each bright night."""
import re,json,numpy as np,pandas as pd
from astropy.time import Time
src=open("joint.py").read().split("# --- clustering")[0]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):exec(src)
rb=lambda d:d.band.isin(["r","o","G"])
up=lambda d:(rb(d)&(d.loss<-.12)&(-d.loss/d.err>=5))|(~rb(d)&(d.loss<-.20)&(-d.loss/d.err>=4))
S["up"]=up(S);K["up"]=up(K);S["dip"]=rule(S)
S["d19"]=S.mjd.between(58819,58836)
s=S[~S.d19].groupby(["survey","band"]).agg(nights=("mjd","size"),dips=("dip","sum"),bright=("up","sum"));c=K.groupby(["survey","band"]).agg(c_nights=("mjd","size"),c_dips=("dip","sum"),c_bright=("up","sum"));print(s.join(c).fillna(0).astype(int).to_string())
print("\nsame-night other bands on bright nights (loss<0 = bright)")
for r in S[S.up].itertuples():
    q=S[(abs(S.mjd-r.mjd)<1.2)&(S.index!=r.Index)];print(Time(r.mjd,format="mjd").iso[:16],r.survey,r.band,f"{-r.loss:+.2f}+-{r.err:.2f}","|"," ".join(f"{x.survey}{x.band}({24*(x.mjd-r.mjd):+.1f}h){-x.loss:+.2f}+-{x.err:.2f}" for x in q.itertuples()))
print("\nATLAS exposures")
import atlas_analyze as A
d=A.load("star");
for m in(60327,61392,58368,60908,58816,60174,60266,61324,59609):
    q=d[d.MJD.between(m,m+1)];print(m,q.F.iloc[0],[(round(24*60*(t-q.MJD.min())),u,e,round(x,1)) for t,u,e,x in zip(q.MJD,q.uJy,q.duJy,q["chi/N"])])
