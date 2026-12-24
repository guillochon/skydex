"""SkyMapper DR4: change of each target and of field stars relative to the field in the same image."""
import pandas as pd,numpy as np,warnings;warnings.simplefilter("ignore")
W=dict(M=[(2014,2016.35,"base"),(2016.38,2017.35,"FADE1"),(2017.4,2018.87,"base"),(2018.87,2020.1,"FADE2"),(2020.1,2030,"after")],P=[(2014,2016.04,"base"),(2016.05,2017.5,"FADE1"),(2017.5,2019.6,"partial"),(2019.6,2030,"after")],J=[(2014,2016.27,"base"),(2016.27,2016.95,"FADE"),(2016.98,2030,"base")])
A=[]
for k in "MPJ":
    d=pd.read_csv(f"smp_{k}.csv");d["yr"]=2000+(d.date-51544.5)/365.25 if d.date.max()<1e5 else 2000+(d.date-2451545)/365.25
    d=d[(d.e_mag_psf<.1)&(d["flags"]<4)&(d.nimaflags<5)];tid=d.sort_values("sep").object_id.iloc[0]
    for f,g in d.groupby("filter"):
        g=g[g.exp_time>=20] if 0 else g
        md=g.groupby("object_id").mag_psf.transform("median");g=g.assign(dd=g.mag_psf-md)
        tm=md[g.object_id==tid]; 
        if len(tm)==0: continue
        for im,x in g.groupby("image_id"):
            t=x[x.object_id==tid];c=x[(x.object_id!=tid)&(abs(md[x.index]-tm.iloc[0])<2.0)]
            if len(t)==0 or len(c)<4: continue
            w=1/(c.e_mag_psf**2+.01**2);z=np.median(c.dd);sd=1.4826*np.median(abs(c.dd-z));A.append(dict(k=k,f=f,yr=t.yr.iloc[0],exp=t.exp_time.iloc[0],d=t.dd.iloc[0]-z,e=np.sqrt(t.e_mag_psf.iloc[0]**2+(1.25*sd/len(c)**.5)**2+.01**2),sd=sd,n=len(c),fwhm=t.fwhm_mean.iloc[0]))
A=pd.DataFrame(A);A["win"]=[next((n for a,b,n in W[k] if a<=y<b),"?") for k,y in zip(A.k,A.yr)]
for (k,f),g in A.groupby(["k","f"]):
    b=g[g.win=="base"]
    b0=np.average(b.d,weights=b.e**-2) if len(b) else np.nan;A.loc[g.index,"off"]=g.d-b0
A.round(4).to_csv("skymapper.csv",index=False);print(A[A.k!="X"].sort_values(["k","yr"]).round(3).to_string())
