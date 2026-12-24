"""Epoch XP: flux ratio bright/faint versus wavelength; epoch photometry with errors: colour slope."""
import pandas as pd,numpy as np
csv=lambda f:pd.read_csv(f"dl/{f}.bin")
P=lambda s:np.array([float(x) if x.strip() not in("null","NaN","") else np.nan for x in str(s).strip("()").split(",")])
ep=csv("EPOCH_PHOTOMETRY");ep["t"]=2010+ep.g_obs_time/365.25
ep[["t","g_mag","g_flux_over_error","bp_mag","bp_flux","bp_flux_error","rp_mag","rp_flux","rp_flux_error","bp_obs_time","rp_obs_time","g_obs_time","transit_id"]].to_csv("gaia_ep.csv",index=False)
v=ep.groupby((ep.t*20).round()/20).agg(t=("t","mean"),n=("t","size"),g=("g_mag","mean"),sg=("g_mag","std"),bp=("bp_mag","mean"),rp=("rp_mag","mean"));print(v.round(3).to_string())
d=ep.dropna(subset=["bp_mag","rp_mag","g_mag"]);c=d.bp_mag-d.rp_mag;e=1.0857*np.hypot(d.bp_flux_error/d.bp_flux,d.rp_flux_error/d.rp_flux)
for s in (0,.02,.05):
    w=1/np.sqrt(e**2+s**2);A=np.c_[np.ones(len(d)),d.g_mag-16];m=np.linalg.lstsq(A*w.values[:,None],c*w,rcond=None)[0];C=np.linalg.inv((A*w.values[:,None]).T@(A*w.values[:,None]));r=(c-A@m)*w;print("extra",s,m,np.sqrt(np.diag(C)),"chi2",(r**2).sum(),len(d))
print((c-A@m).describe())
X=csv("EPOCH_SPECTRUM_XP");X=X.merge(ep[["transit_id","g_mag"]],on="transit_id",how="left");g=np.arange(0,60,2.)
for b in("bp","rp"):
    F=[]
    for j in range(len(X)):
        u=P(X[b+"_pseudo_wavelength"][j]);f=P(X[b+"_flux"][j]);
        if len(u)<30 or len(u)!=len(f): F.append(g*np.nan);continue
        o=np.argsort(u);F.append(np.interp(g,u[o],f[o]))
    F=np.array(F);t=2010+X[b+"_obs_time"].values/365.25;ok=(g>=12)&(g<=46);F=F/np.nansum(F[:,ok],1)[:,None]
    sm=np.where(np.nansum(F,1)>0,1,0)
    fa=(t<2015.6)&(sm>0);br=(t>2018.9)&(sm>0);A=np.nanmedian(F[fa],0);B=np.nanmedian(F[br],0);rng=np.random.default_rng(1)
    s=np.nanstd([np.nanmedian(F[rng.choice(np.where(fa)[0],fa.sum())],0)/np.nanmedian(F[rng.choice(np.where(br)[0],br.sum())],0) for _ in range(500)],0)
    print(b,fa.sum(),br.sum());R=A/B
    q=(B>.01);print("weighted chi2 of flat ratio",(((R-1)/s)**2)[q].sum(),q.sum())
    for x,y,z,qq in zip(g,R,s,B):
        if qq>.01: print(x,round(y,3),round(z,3),round(qq,4))
