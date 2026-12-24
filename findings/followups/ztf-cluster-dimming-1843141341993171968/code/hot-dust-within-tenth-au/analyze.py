"""Recompute the headline numbers from the tables next to this file (numpy, pandas, scipy). Run from anywhere."""
import os,numpy as np,pandas as pd
from scipy.optimize import minimize,brentq
H=os.path.dirname(os.path.abspath(__file__));rd=lambda f:pd.read_csv(os.path.join(H,f))
z=rd("ztf_epochs.csv");out=~z.mjd.between(59126,59193)&(z.catflags==0);z["d"]=z.mag-z.oid.map(z[out].groupby("oid").mag.median())
q=z[(z.catflags==0)&(z.source=="target")];ev=q[q.mjd.between(59129,59190)]
print("ZTF outside event: faintest offsets",q[out].sort_values("d").tail(3)[["mjd","filtercode","d"]].round(3).values.tolist(),"last epoch",q.mjd.max())
print("10-day means of r,g dimming:",[(int(a),*[round(ev[(ev.filtercode==f)&ev.mjd.between(a,a+10)].d.mean(),2) for f in("zr","zg")]) for a in range(59129,59189,10)])
r=ev[ev.filtercode=="zr"];print("largest r changes between visits <=4 d apart:",sorted([(round(b-a,2),round(t,1),round(u-t,1)) for a,b,t,u in zip(r.d[:-1],r.d[1:],r.mjd[:-1],r.mjd[1:]) if u-t<4.1],key=lambda x:-abs(x[0]))[:4])
nb=z[(z.source!="target")&(z.catflags==0)&z.mjd.between(59129,59190)];print("neighbour same nights: scatter",nb.groupby("filtercode").d.std().round(3).to_dict(),"largest",round(nb.d.abs().max(),3))
g=ev[ev.filtercode=="zg"];L=[]
for x in r.itertuples():
    y=g.loc[(g.mjd-x.mjd).abs().idxmin()]
    if abs(y.mjd-x.mjd)<.5: L.append((x.d,y.d,x.magerr,y.magerr))
L=np.array(L);f=lambda p:.5*sum((L[:,1]-p[0]*L[:,0])**2/(v:=L[:,3]**2+(p[0]*L[:,2])**2+p[1]**2*(1+p[0]**2))+np.log(v));p=minimize(f,[1.1,.05],method="Nelder-Mead").x
print("dg/dr %.2f, extra same-night scatter %.3f mag per epoch, chi2 without it %.0f for %d pairs"%(p[0],abs(p[1]),((L[:,1]-p[0]*L[:,0])**2/(L[:,3]**2+(p[0]*L[:,2])**2)).sum(),len(L)))
n=rd("neowise_visit_relative_flux.csv")
for b in("W1","W2"):
    a=n[n.band==b];v=[c for c in a if c.startswith("v")];t=a[a.is_target==1][v].iloc[0];c=a[a.is_target==0][v];print(b,"target event",t.v13,"other visits sd",round(t.drop("v13").std(),3),"next visit",t.v14,"| %d field stars x %d visits: largest rise"%c.shape,round(c.max().max(),3))
w=rd("neowise_target_exposures.csv");e=w.mjd.between(59140,59150);F={}
for b,s in((1,309.54e6),(2,171.787e6)): x=s*10**(-.4*w[f"w{b}mpro"]);F[b]=(x[~e].mean(),x[e].mean(),x[e].std()/e.sum()**.5);print(f"W{b} quiet %.0f, event %.0f +- %.0f uJy"%F[b])
h=lambda T:(4.6028/3.3526)**3*np.expm1(14387.8/4.6028/T)/np.expm1(14387.8/3.3526/T);rng=np.random.default_rng(0);Ls=.095;M=.63
for k in(0,.5,1):
    T=[]
    for _ in range(3000):
        x1,x2=[F[b][1]+rng.normal()*F[b][2]-F[b][0]*(1-.32*k) for b in(1,2)]
        if h(200)<x1/x2<h(9000): T.append(brentq(lambda T:h(T)-x1/x2,200,9000))
    T=np.percentile(T,[50,16,84]);a=(278.3/T)**2*Ls**.5;print("black grains, WISE dimming = %.1f x optical: T %.0f [%.0f-%.0f] K, distance %.3f AU, period %.1f d [%.1f-%.1f]"%(k,*T,a[0],*[365.25*(u**3/M)**.5 for u in(a[0],a[2],a[1])]))
s=rd("spherex_vs_catwise.csv")
for k in("r_w1","r_w2"): c=s[s.star!=0][k];print("SPHEREx",k,"target/controls %.3f, star-to-star scatter %.3f"%(s[s.star==0][k].iloc[0]/c.median(),1.48*(c-c.median()).abs().median()/c.median()))
u=rd("gaia_dr4_g_epochs.csv");print("Gaia DR4",len(u),"transits",u.year.min(),u.year.max(),"faintest +%.3f"%(u.g_mag.max()-u.g_mag.median()))
o=q[out]
for P in(12.79,):
    for b in("zg","zr"):
        y=o[(o.filtercode==b)&(o.d.abs()<.12)];x=2*np.pi*y.mjd/P;A=np.c_[np.cos(x),np.sin(x),x**0];c=np.linalg.lstsq(A,y.d,rcond=None)[0];print("12.79 d",b,"amplitude %.4f +- %.4f"%(np.hypot(c[0],c[1]),(y.d-A@c).std()*(2/len(y))**.5))
