"""TESS tests: (1) sector 59 profile with and without holding out the dip; (2) hold-out nulls: same 16-day / 9-day hold-outs in quiet sectors; (3) injection of the December 2019 profile; (4) scale to fractional loss."""
import sys;sys.argv=["x","6"]
import tess_all as T,numpy as np,pandas as pd,glob,json
L={int(f.split("-s")[1][:4]):T.load(f) for f in sorted(glob.glob("tess/*.fits"))};pos=["star","rot90","rot180","rot270"];O={}
def bins(d,h=6):b=d.assign(n=np.floor(d.mjd*24/h)*h/24).groupby("n");m=b[pos].median();return m[b.size()>=6*h/6/2]
a=T.reduce(*L[59],59,6);T.MASK={19:T.MASK[19]};b=T.reduce(*L[59],59,6);print("sector 59, 12-h bins: held out | not held out");x=bins(a,12);y=bins(b,12);print(pd.concat([x,y.star.rename("star_nohold")],axis=1).round(1).to_string())
N=[]
for s in(26,73,86):
    t0,t1=L[s][0].min(),L[s][0].max()
    for ln in(9,16):
        for st in np.linspace(t0+1,t1-ln-1,4):
            m=bins(T.reduce(*L[s],s,6,extra=[(st,st+ln)]),12);k=(m.index>st)&(m.index<st+ln)
            for p in pos:N.append(dict(sector=s,length=ln,pos=p,min=m[p][k].min(),mean=m[p][k].mean()))
N=pd.DataFrame(N);print(N.groupby(["length","pos"])[["min","mean"]].agg(["min","median","max"]).round(1).to_string());O["holdout_null_min"]=float(N["min"].min());O["holdout_null_mean_range"]=[float(N["mean"].min()),float(N["mean"].max())]
# injection of a 16-d profile, 50 e/s deep, in quiet sectors (whole pipeline)
prof=lambda t,c:-50*np.clip(1-abs(t-c)/8.2,0,None)
I=[]
for s in(26,73,86):
    c=(L[s][0].min()+L[s][0].max())/2;base=T.reduce(*L[s],s,6,extra=[(c-8.5,c+8.5)]);d=T.reduce(*L[s],s,6,inject=lambda t:prof(t,c),extra=[(c-8.5,c+8.5)]);g=prof(d.mjd,c);I.append(np.polyfit(g,d.star,1)[0]);print("inject sector",s,"recovered fraction",round(I[-1],2))
O["injection_recovered"]=[float(i) for i in I]
# scale
d=pd.read_csv("tess_nc6.csv");d=d[d.sector==19];M=[]
at=pd.read_csv("atlas_nights.csv");at=at[(at.name=="star")&(at.F=="o")&at.mjd.between(58815,58841)];z=pd.read_csv("ztf_nights.csv");z=z[(z.name=="star")&(z.b=="zr")&z.mjd.between(58815,58841)]
for r in at.itertuples():M.append(("ATLAS o",r.mjd,r.rel))
for r in z.itertuples():M.append(("ZTF r",r.mjd,10**(-.4*r.dm)-1))
M+=[("Gaia RP",58831.45,.43-1)]
for i,(n,t,v) in enumerate(M):
    k=abs(d.mjd-t)<.15;q=abs(d.mjd-t)<.6;M[i]=(n,t,v,d.star[k].median() if k.sum()>5 else np.nan,d.star[q].median() if q.any() else np.nan)
M=pd.DataFrame(M,columns=["src","mjd","loss","tess","tess_wide"]).sort_values("mjd");print(M.round(2).to_string(index=False));k=M.tess.notna()&(M.loss<-.1);f=(M.tess*M.loss)[k].sum()/(M.loss**2)[k].sum();print("TESS flux of star (e/s)",f,"residual scatter in fraction",(M.tess[k]/f-M.loss[k]).std());O["tess_star_flux"]=float(f);O["scale_scatter"]=float((M.tess[k]/f-M.loss[k]).std());json.dump(O,open("tess_tests.json","w"),indent=1)
