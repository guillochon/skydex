"""SDSS repeat imaging: change of PG 1526+014 and of every field star between runs, after removing the median field-star change."""
import pandas as pd,numpy as np
d=pd.read_csv("sdss_P.tsv",sep="\t",comment="#",skipinitialspace=True).iloc[2:]
d.columns=[c.strip() for c in d];
for c in d: 
    if c!="objID": d[c]=pd.to_numeric(d[c],errors="coerce")
o=d.objID.str.strip().astype("int64");d["run"]=(o.values>>32)&0xffff;d["cam"]=(o.values>>29)&7;d["ep"]=d.MJD.round(1)
d["sep"]=np.hypot((d.RA_ICRS-232.16433)*np.cos(np.radians(1.2167)),d.DE_ICRS-1.21674)*3600
print(d.groupby(["run","cam","ep"]).size());B="ugriz"
d=d.sort_values("mode");R={}
from scipy.spatial import cKDTree
xy=lambda q:np.c_[q.RA_ICRS*np.cos(np.radians(1.2167)),q.DE_ICRS]*3600
runs=sorted(d.run.unique());ref=d[d.run==runs[0]].drop_duplicates(["RA_ICRS","DE_ICRS"])
out=[]
for r in runs[1:]:
    q=d[d.run==r];D,i=cKDTree(xy(q)).query(xy(ref));k=(D<.7);a=ref[k].reset_index(drop=True);b=q.iloc[i[k]].reset_index(drop=True)
    # drop duplicates from overlapping fields
    u=~pd.Series(np.round(a.RA_ICRS,4).astype(str)+np.round(a.DE_ICRS,4).astype(str)).duplicated();a,b=a[u],b[u]
    for c in B:
        dm=b[c+"mag"]-a[c+"mag"];ug=a.umag-a.gmag;t=a.sep<1
        if not t.any(): continue
        m0=a[c+"mag"][t].iloc[0]
        s=(~t)&(a[c+"mag"]<m0+.8)&(a[c+"mag"]>14.5)&(a["e_"+c+"mag"]<.05);z=dm[s].median();sd=1.4826*np.median(abs(dm[s]-z));bl=s&(ug<1.0)
        out.append(dict(run=r,mjd=b.ep.iloc[0],band=c,star=dm[t].iloc[0],field=z,change=dm[t].iloc[0]-z,scatter=sd,n=s.sum(),maxabs=abs(dm[s]-z).max(),frac=(abs(dm[s]-z)>=abs(dm[t].iloc[0]-z)).mean(),blue=dm[bl].median()-z,nblue=bl.sum()))
O=pd.DataFrame(out);O.round(4).to_csv("sdss_change.csv",index=False);print(O.round(3).to_string())
print(d[d.sep<1][["run","MJD","mode"]+[c+"mag" for c in B]])
