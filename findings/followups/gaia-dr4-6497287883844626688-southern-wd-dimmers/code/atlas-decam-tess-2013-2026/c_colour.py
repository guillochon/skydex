"""Does star C change by the same fraction in blue and red light? Gaia BP and RP against G; ATLAS c against o in 90 d means. Slope 1 = grey. Bootstrap errors. -> c_colour.json"""
import json,numpy as np,pandas as pd
import atlas_analyze as Z
r=np.random.default_rng(3);out={}
def odr(x,y,ex,ey):   # errors in both axes, intrinsic none
    b=np.linspace(-1,4,1001);w=1/(ey**2+b[:,None]**2*ex**2);xm=(w*x).sum(1)/w.sum(1);ym=(w*y).sum(1)/w.sum(1);c=(w*(y-ym[:,None]-b[:,None]*(x-xm[:,None]))**2).sum(1);return b[c.argmin()]
def boot(x,y,ex,ey,n=300): v=[odr(*(q[i] for q in (x,y,ex,ey))) for i in (r.integers(0,len(x),len(x)) for _ in range(n))];return round(float(odr(x,y,ex,ey)),2),round(float(np.std(v)),2),len(x)
g=pd.read_csv("gaiaep_C.csv");fr=lambda f:f/np.nanmedian(f)
G,B,R=[fr(g[c].values) for c in ("g_flux","bp_flux","rp_flux")];eg,eb,er=[1/g[c].values for c in ("g_flux_over_error","bp_flux_over_error","rp_flux_over_error")]
t=g.g_obs_time.values;o=np.argsort(t);v=np.empty(len(t));v[o]=np.r_[0,np.cumsum(np.diff(t[o])>5)]      # visits: gaps > 5 d; error of a visit mean from the within-visit scatter of that band
for n,y,e in (("BP_vs_G",B,eb),("RP_vs_G",R,er)):
    q=np.isfinite(y*G*e)&(e<.2);D=pd.DataFrame(dict(v=v[q],G=G[q],y=y[q]));m=D.groupby("v").mean();c=D.groupby("v").size();w=D-D.groupby("v").transform("mean").reindex(D.index);sy=np.sqrt((w.y**2).sum()/(len(D)-len(m)));sg=np.sqrt((w.G**2).sum()/(len(D)-len(m)))
    out[n]=boot(m.G.values,m.y.values,sg/np.sqrt(c.values),sy/np.sqrt(c.values));out[n+"_noise_per_epoch"]=round(float(sy),3)
d,_=Z.load("C_star");s={}
for b in "co": N=Z.zero(d[d.F==b],floor=.02);k=np.floor(N.t/90);s[b]=N.groupby(k).apply(lambda v:pd.Series(dict(m=np.average(v.rel,weights=v.e**-2),e=(v.e**-2).sum()**-.5,n=len(v))),include_groups=False)
j=s["c"].join(s["o"],lsuffix="_c",rsuffix="_o").dropna();j=j[(j.n_c>1)&(j.n_o>3)];out["ATLAS_o_vs_c"]=boot(*(j[k].values for k in ("m_c","m_o","e_c","e_o")));print(out);json.dump(out,open("c_colour.json","w"),indent=1)
