"""Collect the small tables that the figure and the text use."""
import pandas as pd,numpy as np,json
from astropy.time import Time
from astropy import constants as K,units as u
S=pd.read_csv("star_all.csv");S.round(4).to_csv("star_nights.csv",index=False)
t=pd.read_csv("tess_nc6.csv");J=json.load(open("tess_tests.json"));F=J["tess_star_flux"]
t["bin"]=np.floor(t.mjd*4)/4+.125;g=t.groupby(["sector","bin"]);m=g[["star","rot90","rot180","rot270"]].median()/F;m["cadences"]=g.size();m=m[m.cadences>=6].reset_index().rename(columns=dict(bin="mjd"));m.round(4).to_csv("tess_6h.csv",index=False)
a=m[m.sector==19];d=-a.star.values;x=a.mjd.values
def cross(l):
    k=np.where(d>l)[0];return x[k[0]],x[k[-1]]
O=dict(tess_19=dict(peak_loss=float(d.max()),peak_mjd=float(x[d.argmax()]),peak_date=Time(x[d.argmax()],format="mjd").iso[:16],above_10pct=[*map(float,cross(.10))],above_half=[*map(float,cross(d.max()/2))],controls_max=float(abs(a[["rot90","rot180","rot270"]].values).max())))
O["tess_19"]["days_above_10pct"]=O["tess_19"]["above_10pct"][1]-O["tess_19"]["above_10pct"][0]+.25;O["tess_19"]["days_above_half"]=O["tess_19"]["above_half"][1]-O["tess_19"]["above_half"][0]+.25
O["tess_19"]["dates_10pct"]=[Time(v,format="mjd").iso[:10] for v in O["tess_19"]["above_10pct"]]
b=m[m.sector==59];k=b.star<-.10;O["tess_59"]=dict(peak_loss=float(-b.star.min()),at=Time(b.mjd[b.star.idxmin()],format="mjd").iso[:16],controls_max=float(abs(b[["rot90","rot180","rot270"]].values).max()),above_10pct=[Time(v,format="mjd").iso[:16] for v in (b.mjd[k].min(),b.mjd[k].max())])
q=m[m.sector.isin([26,73,86])];O["tess_quiet"]=dict(days=len(q)*.25,deepest_6h=float(-q.star.min()),controls_deepest_6h=float(-q[["rot90","rot180","rot270"]].values.min()))
# 24 September 2012
f=pd.read_csv("ptf_raw.csv");f=f[f.band=="R"];r=pd.read_csv("ptf_frames.csv");s=r[r.mjd.between(56194.2,56194.3)][["mjd","rel","err"]].assign(star="target")
SID=490716751059021056;ref=f.groupby("sid").flux.median();gm=f.groupby("sid").g.first();n=f[f.mjd.between(56194.2,56194.3)].copy();n["r"]=n.flux/n.sid.map(ref);cal=n[n.g.between(14.2,17)&(n.sid!=SID)&n.iso].groupby("mjd").r.median();n["rel"]=n.r/n.mjd.map(cal)
z=n[(n.sid!=SID)&n.g.between(16.6,18.1)&n.iso&(n["cov"]>.95)];z=z.groupby("sid").filter(lambda v:len(v)==3);c=z[["mjd","rel","err","sid"]].rename(columns=dict(sid="star"));c["err"]=z.err/z.sid.map(ref);P=pd.concat([s,c]);P.round(5).to_csv("ptf_2012_09_24.csv",index=False)
v=s.sort_values("mjd");drop=(v.rel.iloc[0]-v.rel.iloc[-1])/1.0;dt=(v.mjd.iloc[-1]-v.mjd.iloc[0])*1440
o=dict(rel=v.rel.round(3).tolist(),err=v.err.round(3).tolist(),mjd=v.mjd.tolist(),minutes=dt,n_controls=int(c.star.nunique()),control_range=[float(c.rel.min()),float(c.rel.max())],control_max_drop=float((c.sort_values("mjd").groupby("star").rel.first()-c.sort_values("mjd").groupby("star").rel.last()).max()))
# slowest straight opaque edge that hides the observed loss (from 1.0) of a uniform disc in dt
from scipy.optimize import brentq
A=lambda h:(np.arccos(1-h)-(1-h)*np.sqrt(2*h-h*h))/np.pi;h=brentq(lambda h:A(h)-(1-v.rel.iloc[-1]),.01,1)
for R in(.4,.5,.6):
    vel=(h*R*u.R_sun/(dt*u.min)).to(u.km/u.s);ax=(K.G*.41*u.M_sun/vel**2).to(u.au);o[f"R{R}"]=dict(v_min_kms=vel.value,a_max_au=ax.value,P_max_days=365.25*np.sqrt(ax.value**3/.41))
O["ptf_2012_09_24"]=o;json.dump(O,open("summary_parts.json","w"),indent=1);print(json.dumps(O,indent=1))
