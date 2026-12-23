"""Gaia DR4 epochs of star C: the 4.019 d period before and after removing a slow trend (mean in each Gaia visit season, gaps > 25 d), against shuffles. -> c_gaia_period.json"""
import json,numpy as np,pandas as pd
from astropy.timeseries import LombScargle
g=pd.read_csv("gaiaep_C.csv").dropna(subset=["g_mag"]);t=(g.g_obs_time+55197).values;o=np.argsort(t);t=t[o];y=g.g_mag.values[o];e=np.hypot(1.086/g.g_flux_over_error.values[o],.01)
f=np.arange(1/400,1/.1,1/(t[-1]-t[0])/5);r=np.random.default_rng(2);n=abs(f-1/4.019)<.0006
v=np.r_[0,np.cumsum(np.diff(t)>25)];dt=lambda u:u-pd.Series(u).groupby(v).transform("mean").values;z=dt(y);out={"n":len(t),"seasons":int(v[-1]+1),"scatter_mag":round(float(y.std()),3),"scatter_within_seasons":round(float(z.std()),3),"median_error":round(float(np.median(e)),3)}
for k,q in (("raw",y),("detrended",z)):
    P=LombScargle(t,q,e).power(f);M=[]
    for _ in range(40):
        p=r.permutation(len(t));M.append(LombScargle(t,q[p],e[p]).power(f).max())
    a=LombScargle(t,q,e).model_parameters(1/4.019);out[k]=dict(best_d=round(float(1/f[P.argmax()]),4),best=round(float(P.max()),3),shuffled_95pct=round(float(np.percentile(M,95)),3),power_4019=round(float(P[n].max()),3),amp_4019=round(float(np.hypot(a[-1],a[-2])),3),fap_shuffle=float(np.mean(np.array(M)>=P.max())))
I=[LombScargle(t,dt(y+.06*np.sin(2*np.pi*t/4.019+h)),e).power(f[n]).max() for h in np.arange(0,6.28,.52)];out['injected_0.06mag_after_detrending']=[round(float(min(I)),3),round(float(max(I)),3)]
print(json.dumps(out,indent=1));json.dump(out,open("c_gaia_period.json","w"),indent=1)
