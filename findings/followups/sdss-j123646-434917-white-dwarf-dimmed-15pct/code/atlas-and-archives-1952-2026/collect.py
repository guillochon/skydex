"""Write the small tables the figure and the text use: star_nights.csv (ATLAS), ztf_months.csv, ztf_new_nights.csv, ps1_critical.csv, summary.json."""
import pickle,json,numpy as np,pandas as pd
LC=pickle.load(open("lcs.pkl","rb"));R=json.load(open("atlas_results.json"));S=LC["star"];S.drop(columns="n").round(4).to_csv("star_nights.csv",index=False);out={}
wm=lambda f,e:(float(np.average(f,weights=e**-2.)),float((e**-2.).sum()**-.5))
EV=(S.t>58294)&(S.t<58340);b=S.assign(b=np.where(EV,-1,(S.t//60).astype(int))).groupby("b");A=pd.DataFrame([dict(mjd=g.t.mean(),rel=1+wm(g.rel,g.e)[0],err=wm(g.rel,g.e)[1],n=len(g)) for _,g in b if len(g)>=4]);A.round(4).to_csv("atlas_60d.csv",index=False)
q=S[S.t>60853];out["atlas_since_mid2025"]=[1+wm(q.rel,q.e)[0],wm(q.rel,q.e)[1],len(q),float(q.t.min()),float(q.t.max())]
q=S[S.t<58285];out["atlas_pre2018event"]=[1+wm(q.rel,q.e)[0],wm(q.rel,q.e)[1],len(q)]
comps=[k for k in R["targets"] if k.startswith("comp")];rings=[k for k in R["targets"] if k.startswith("ring")]
out["atlas_event"]={k:R["targets"][k]["event"] for k in R["targets"]};out["atlas_deepest_outside"]={k:[R["targets"][k]["deepest_outside"][0]]+list(R["targets"][k]["deepest_outside"][1]) for k in R["targets"]}
z=pd.read_csv("ztf/star.csv");z=z[(z.catflags==0)&z.filtercode.isin(["zg","zr"])].copy();o=[];z["f"]=0.;z["e"]=0.
for (F,i),g in z.groupby(["filtercode","oid"]):
    m=g[(g.mjd<58285)|(g.mjd>58417)].mag.median();z.loc[g.index,"f"]=10**(-.4*(g.mag-m));z.loc[g.index,"e"]=.921*g.magerr*10**(-.4*(g.mag-m))
z["b"]=(z.mjd//60).astype(int);Z=pd.DataFrame([dict(mjd=g.mjd.mean(),rel=wm(g.f,g.e)[0],err=wm(g.f,g.e)[1],n=len(g)) for _,g in z.groupby("b") if len(g)>=4]);Z.round(4).to_csv("ztf_60d.csv",index=False);out["ztf_last_mjd"]=float(z.mjd.max())
q=Z[Z.mjd>58420];out["ztf_60d_min_after_2018"]=[float(q.rel.min()),float(q.err[q.rel.idxmin()]),float(q.mjd[q.rel.idxmin()])]
q=z[z.mjd>60600];out["ztf_2025season"]=list(wm(q.f,q.e))+[len(q)]
n=pd.read_csv("ztfim_phot.csv");s=n[(n.ref==19.421)|(n.ref==19.476)];s=s[(s.mjd>60853.3)&(s.ef<.5)].copy();s["n"]=s.mjd.astype(int)
N=pd.DataFrame([dict(mjd=g.mjd.mean(),rel=wm(g.f,g.ef)[0],err=wm(g.f,g.ef)[1],n=len(g)) for _,g in s.groupby("n")]);N.round(4).to_csv("ztf_new_nights.csv",index=False);out["ztf_new"]=dict(all=list(wm(s.f,s.ef)),frames=len(s),nights=len(N),mjd=[float(s.mjd.min()),float(s.mjd.max())])
c=n[(n.i!=s.i.iloc[0])&(n.mjd>60853.3)&(n.ef<.5)].groupby("i").apply(lambda g:wm(g.f,g.ef)[0]);out["ztf_new"]["comps_median_sd"]=[float(c.median()),float(1.4826*np.median(abs(c-c.median()))),len(c)]
P=pd.read_csv("ps1_star.csv");C=pd.read_csv("ps1_comps.csv");rows=[]
for nt,bd in ((55701,"y"),(55936,"y"),(55941,"z"),(55968,"i"),(56295,"y")):
    r=P[(P.night==nt)&(P.band==bd)].iloc[0];k=C[(C.night==nt)&(C.band==bd)];rows.append(dict(date=r.date,mjd=round(r.mjd,3),band=bd,rel=round(r.rel,3),err=round(r.err,3),frames=int(r.n),n_comp=len(k),comp_median=round(k.rel.median(),3),comp_sd=round(k.rel.std(),3),comp_min=round(k.rel.min(),3),comps_as_faint=int((k.rel<=r.rel).sum())))
pd.DataFrame(rows).to_csv("ps1_critical.csv",index=False);print(pd.DataFrame(rows).to_string())
json.dump(out,open("summary.json","w"),indent=1);print(json.dumps(out))
