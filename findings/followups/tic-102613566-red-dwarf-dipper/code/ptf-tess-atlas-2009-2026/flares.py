"""PTF frames on the star's two bright nights and on 24 September 2012, against comparison stars."""
import pandas as pd,numpy as np,json
SID=490716751059021056;S=pd.read_csv("star_all.csv");print(S[S.mjd.between(59049,59058)].round(3).to_string())
r=pd.read_csv("ptf_raw.csv");r=r[(r.band=="R")&r.iso];ref=r.groupby("sid").flux.median();O={}
for name,a in(("2012-02-02",55959),("2012-07-17",56125),("2012-09-24",56194)):
    n=r[r.mjd.between(a,a+1)&(r["cov"]>.95)].copy();n["q"]=n.flux.values/ref.reindex(n.sid).values
    z=n[n.g.between(14.2,17)&(n.sid!=SID)].groupby("mjd").q.median();n["rel"]=n.q.values/z.reindex(n.mjd).values
    c=n[(n.sid!=SID)&n.g.between(16.6,18.1)].groupby("mjd").rel.agg(["size","min","median","max"]).round(3);t=n[n.sid==SID].set_index("mjd").rel.round(3)
    c["star"]=t;c["minutes"]=((c.index-c.index.min())*1440).round(0);print(name);print(c.to_string());O[name]=c.reset_index().to_dict("records")
json.dump(O,open("ptf_bright_nights.json","w"),indent=1)
