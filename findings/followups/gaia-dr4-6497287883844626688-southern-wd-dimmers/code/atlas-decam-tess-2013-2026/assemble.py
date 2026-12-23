"""Collect small public tables from the working files. -> epochs_A.csv, epochs_C.csv, atlas_60d.csv"""
import numpy as np,pandas as pd,glob
import atlas_analyze as Z
pc=lambda dm:100*10**(-.4*dm);iso=lambda m:pd.to_datetime(m+2400000.5,unit="D",origin="julian").dt.strftime("%Y-%m-%d")
for k in "AC":
    g=pd.read_csv(f"gaiaep_{k}.csv").dropna(subset=["g_mag"]);t=g.g_obs_time+55197;q=(t<58127.5) if k=="A" else t>0;d=g.g_mag-g.g_mag[q].median()
    R=[pd.DataFrame(dict(mjd=t,survey="Gaia",band="G",fainter_mag=d,err=1.0857/g.g_flux_over_error,comparison_median=np.nan,comparison_max=np.nan,n_comparison=np.nan))]
    for f,s in (("sm_star.csv","SkyMapper"),("dc_star.csv","DECam")):
        x=pd.read_csv(f);x=x[(x.k==k)&(x.e<.15)&x.band.isin(list("grizY"))]
        if s=="DECam": x=x[x.mjd<59000]
        R.append(pd.DataFrame(dict(mjd=x.mjd,survey=s,band=x.band,fainter_mag=x.dm,err=x.e,comparison_median=x.cmed,comparison_max=x.cmax,n_comparison=x.nc)))
    A=pd.concat(R).sort_values("mjd");A["pct"]=pc(A.fainter_mag);A.insert(1,"date",iso(A.mjd));A.round(4).to_csv(f"epochs_{k}.csv",index=False)
o=[]
for f in sorted(glob.glob("lc/*_diff.csv")):
    n=f.replace("\\","/").split("/")[1][:-9]
    if n[0]=="B": continue
    d,_=Z.load(n);N=Z.zero(d)
    for b,g in N.groupby(np.floor((N.t-57600)/60)):
        w=g.e**-2
        if len(g)>=3: o.append((n,round(np.average(g.t,weights=w),1),len(g),round(100*(1+np.average(g.rel,weights=w)),1),round(100*w.sum()**-.5,1)))
pd.DataFrame(o,columns=["name","mjd","nights","pct","err"]).to_csv("atlas_60d.csv",index=False);print("ok")
