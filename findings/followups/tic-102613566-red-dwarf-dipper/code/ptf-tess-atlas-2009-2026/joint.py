"""Join all nightly series, list dips by one rule, compare with control stars, test clustering, periodicity and colours.
Rule: red bands (PTF R, ZTF r, ATLAS o, Gaia G) at least 12% faint at >=5 sigma; blue bands (g, c) at least 20% faint at >=4 sigma. Nights joined into one event if <=10 d apart."""
import os,json,numpy as np,pandas as pd
from astropy.time import Time
rng=np.random.default_rng(20261222);R=[];C=[]
p=pd.read_csv("ptf_nightly.csv");R+=[("PTF",{"R":"r","G":"g"}[b],t,1-v,np.hypot(e,.01),k) for b,t,v,e,k in p[["band","mjd","rel","err","k"]].values]
pc=pd.read_csv("ptf_ctrl.csv");C+=[("PTF",{"R":"r","G":"g"}[b],s,t,1-v,np.hypot(e,.01)) for b,s,t,v,e in pc[["band","sid","mjd","rel","err"]].values]
z=pd.read_csv("ztf_nights.csv");z["d"]=1-10**(-.4*z.dm);z["e"]=np.hypot(z.e*np.where(z.b=="zr",.75,.9),.01)*(1-z.d)
for r in z[z.b.isin(["zg","zr"])].itertuples():
    if r.name=="star":R.append(("ZTF",r.b[1],r.mjd,r.d,r.e,r.k))
    else:C.append(("ZTF",r.b[1],r.name,r.mjd,r.d,r.e))
zi=pd.read_csv("ztf_nightly.csv");zi=zi[zi.band.isin(["zg","zr"])]
# images replace the catalogue on dip nights and extend it after the light-curve release
last=z[z.name=="star"].mjd.max()
R=[r for r in R if not(r[0]=="ZTF" and abs(r[2]-58828.257)<.01)]   # 2019-12-11: catalogue point (0.87 mag) contradicted by its own image (1.2 mag PSF, 1.6+-0.7 mag aperture, haze); left out
R=[r for r in R if not(r[0]=="ZTF" and (abs(zi[zi.band=="z"+r[1]].mjd-r[2])<.35).any() and r[3]>.10)]
for r in zi.itertuples():
    if r.mjd>last+.5 or any(x for x in z[(z.name=="star")&(z.b==r.band)&(z.d>.10)].mjd if abs(x-r.mjd)<.35):R.append(("ZTF",r.band[1],r.mjd,1-r.rel,np.hypot(r.err,.01),r.k))
zc=pd.read_csv("ztf_ctrl.csv");zc=zc[zc.band.isin(["zg","zr"])&(zc.mjd>last+.5)];C+=[("ZTF",b[1],s,t,1-v,np.hypot(e,.01)) for b,s,t,v,e in zc[["band","sid","mjd","rel","err"]].values]
a=pd.read_csv("atlas_nights.csv");a=a[a.k>=3]
for r in a.itertuples():
    if r.name_ if 0 else r[6+1]=="star" if 0 else r.name=="star":R.append(("ATLAS",r.F,r.mjd,-r.rel,r.e,r.k))
    elif not r.name.startswith("ring"):C.append(("ATLAS",r.F,r.name,r.mjd,-r.rel,r.e))
g=pd.read_csv("../../../../code/tic-102613566-red-dwarf-dipper/gaia_dr4_epoch_photometry.csv").dropna(subset=["g_flux"]);f=g.g_flux/g.g_flux.median()
R+=[("Gaia","G",t,1-v,.015,1) for t,v in zip(g.mjd,f)]
S=pd.DataFrame(R,columns=["survey","band","mjd","loss","err","k"]).sort_values("mjd").reset_index(drop=True);K=pd.DataFrame(C,columns=["survey","band","star","mjd","loss","err"])
red=lambda d:d.band.isin(["r","o","G"]);rule=lambda d:(red(d)&(d.loss>.12)&(d.loss/d.err>=5))|(~red(d)&(d.loss>.20)&(d.loss/d.err>=4))
flip=lambda d:rule(d.assign(loss=-d.loss))      # the same rule upwards: star too bright
S["dip"]=rule(S);K["dip"]=rule(K);S["bright"]=flip(S);K["bright"]=flip(K);O={}
s=S.assign(n=S.mjd.astype(int));k=K.assign(n=K.mjd.astype(int))
t=pd.DataFrame(dict(star_nights=s.groupby(["survey","band"]).n.nunique(),star_dips=s[s.dip].groupby(["survey","band"]).n.nunique(),ctrl_stars=k.groupby(["survey","band"]).star.nunique(),ctrl_nights=k.groupby(["survey","band"]).size(),ctrl_dips=k.groupby(["survey","band"]).dip.sum(),star_bright=s[s.bright].groupby(["survey","band"]).n.nunique(),star_dips_not_dec2019=s[s.dip&~s.mjd.between(58819,58836)].groupby(["survey","band"]).n.nunique(),ctrl_bright=k.groupby(["survey","band"]).bright.sum())).fillna(0).astype(int);print(t.to_string());print(K[K.dip].round(3).to_string());O["counts"]=[dict(survey=i[0],band=i[1],**{c:int(v) for c,v in r.items()}) for i,r in t.iterrows()]
D=S[S.dip].copy();D["ev"]=(D.mjd.diff()>10).cumsum();D["date"]=[Time(x,format="mjd").iso[:16] for x in D.mjd];print(D[["ev","date","mjd","survey","band","loss","err","k"]].round(3).to_string(index=False))
E=D.groupby("ev").agg(first=("mjd","min"),last=("mjd","max"),n=("mjd","size"),deepest=("loss","max"),surveys=("survey",lambda v:"+".join(sorted(set(v)))),bands=("band",lambda v:"".join(sorted(set(v)))));E["t"]=D.loc[D.groupby("ev").loss.idxmax()].set_index("ev").mjd;E["date"]=[Time(x,format="mjd").iso[:10] for x in E["first"]];print(E.round(2).to_string());
# secure events: deeper than every brightening of the star in the same colour group, or low at >=4 sigma in another band or survey within half a day, or on two consecutive nights in one band, or one PTF frame deeper than the limit
lim={True:float((-S.loss[S.bright&red(S)]).max()),False:float((-S.loss[S.bright&(S.band=="g")]).max())};O["largest_brightening"]=dict(red=lim[True],g=lim[False]);why={}
pf=pd.read_csv("ptf_frames.csv");pf=pf[(pf.band=="R")&(pf.err<.05)];O["ptf_R_frames"]=dict(n=len(pf),below=int(((1-pf.rel>lim[True])&((1-pf.rel)/pf.err>5)).sum()),above=int(((pf.rel-1>lim[True])&((pf.rel-1)/pf.err>5)).sum()))
for ev,q in D.groupby("ev"):
    w=[]
    for r in q.itertuples():
        if r.loss>lim[r.band in "roG"]:w.append("deep")
        z=S[(abs(S.mjd-r.mjd)<.5)&((S.band!=r.band)|(S.survey!=r.survey))]
        if (z.loss/z.err>=4).any():w.append("second band or survey")
        if ((abs(q.mjd-r.mjd-1)<.3)&(q.band==r.band)&(q.survey==r.survey)).any():w.append("two nights")
        if r.survey=="PTF" and ((abs(pf.mjd-r.mjd)<.3)&(1-pf.rel>lim[True])&((1-pf.rel)/pf.err>5)).any():w.append("deep frame")
    why[ev]="; ".join(sorted(set(w)))
E["secure_because"]=pd.Series(why);E["secure"]=E.secure_because!="";S["secure"]=False;S.loc[D.index,"secure"]=D.ev.map(E.secure);print(E[["date","deepest","surveys","secure","secure_because"]].to_string(),O["largest_brightening"],O["ptf_R_frames"]);E.to_csv("events.csv");S.to_csv("star_all.csv",index=False)
# --- clustering and period tests: events redistributed over nights on which the star was observed deeply enough
nights=S[(S.err<.03)|(~red(S)&(S.err<.05))].groupby(S.mjd.astype(int)).mjd.mean().values;
P=1/np.arange(1/2000,1/5,.1/5000);ray=lambda x:np.concatenate([abs(np.exp(2j*np.pi*np.outer(q,x)).sum(1)) for q in np.array_split(1/P,20)])/len(x);stat=lambda x:np.median(np.log10(np.diff(x)))
for tag,T in(("all",np.sort(E.t.values)),("secure",np.sort(E.t[E.secure].values))):
    n=len(T)
    def shuffle():
        while 1:
            x=np.sort(rng.choice(nights,n,replace=False))
            if (np.diff(x)>10).all():return x
    c0=stat(T);cs=np.array([stat(shuffle()) for _ in range(4000)]);r=ray(T);i=r.argmax();m=np.array([ray(shuffle()).max() for _ in range(500)])
    O[tag]=dict(events=n,clustering=dict(median_gap_days=float(10**c0),shuffled_median=float(10**np.median(cs)),p_more_clustered=float((cs<=c0).mean())),period=dict(best_days=float(P[i]),rayleigh=float(r[i]),shuffled_median=float(np.median(m)),p=float((m>=r[i]).mean()),range_days=[5,2000],trials=len(P)));print(tag,O[tag])
json.dump(O,open("joint.json","w"),indent=1)
