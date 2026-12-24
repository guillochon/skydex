"""Joint fit: star x extinction(ASAS-SN g on that date, power law) + blackbody dust. Same on controls (no extinction)."""
import numpy as np,pandas as pd,json,sys
from scipy.optimize import least_squares
from spx3 import *
a=pd.read_csv("asassn_nightly.csv");a=a[(a.e<.15)]
def gfl(t):
    k=abs(a.d+.2-t)<=1.6;w=1/(a.e[k]**2+.12**2)*np.exp(-abs(a.d[k]+.2-t));return ((a.f[k]*w).sum()/w.sum(),w.sum()**-.5) if k.any() else (np.nan,np.nan)
h,c_,kb=6.62607e-34,2.99792e8,1.380649e-23
B=lambda lam,T:1/(lam**3*np.expm1(14387.77/(lam*T)))
z=rel(0,ctl).reset_index(drop=True);gf=np.array([gfl(t) for t in z.mjd]);z["g"]=gf[:,0];z["ge"]=gf[:,1];print("matched within 1.6 d:",np.isfinite(z.g).sum(),"of",len(z))
# 1. short wavelengths: slope of A(lambda) against A_g
for lo,hi in((.74,.95),(.95,1.2),(1.2,1.7),(1.7,2.3)):
    q=z[z.lam.between(lo,hi)&np.isfinite(z.g)&(z.g>.1)];x=-2.5*np.log10(q.g);y=-2.5*np.log10(q.r);k=(x*y).sum()/(x*x).sum();bs=[]
    rng=np.random.default_rng(0)
    for _ in range(500): i=rng.integers(0,len(q),len(q));bs.append((x.values[i]*y.values[i]).sum()/(x.values[i]**2).sum())
    print(f"{lo}-{hi} um n={len(q)} A/A_g={k:.2f}+-{np.std(bs):.2f}  corr {np.corrcoef(x,y)[0,1]:.2f}  mean A {y.mean():.3f}")
# 2. dust: photosphere shape in flux units
Pn=fit(ctl);phot=lambda l:np.exp(np.interp(np.log(l),np.log(gr),Pn[:,0]))
def bbfit(q,ext=True,seed=0,nb=200):
    l=q.lam.values;r=q.r.values;s=np.hypot(q.er.values,.02)
    S=B(l,1.)*0
    def mod(p,l): # p: a0 (mag at 0.9um), T/1000, amplitude (ratio at 4.6um)
        return 10**(-.4*p[0]*(l/.9)**-1.5)+p[2]*(B(l,p[1]*1e3)/phot(l))/(B(4.6,p[1]*1e3)/phot(4.6))
    def f(p,l=l,r=r,s=s): return (mod(p,l)-r)/s
    best=min((least_squares(f,[.1,T,.5],bounds=([-.5,.25,-1],[2,2.5,5]),loss="soft_l1") for T in(.6,1.,1.6)),key=lambda o:o.cost);rng=np.random.default_rng(seed);R=[]
    for _ in range(nb):
        i=rng.integers(0,len(l),len(l));o=least_squares(lambda p:f(p,l[i],r[i],s[i]),best.x,bounds=([-.5,.25,-1],[2,2.5,5]),loss="soft_l1");R.append(o.x)
    return best.x,np.percentile(R,[16,50,84],0),np.array(R),best.cost*2/len(l)
D=(1/(.7865+.045))*3.0857e19;out={}
def phys(p):
    # excess flux at 4.6um: ratio * photosphere (uJy) ; phot() is f*10^(.4G)
    F=p[2]*phot(4.6)*10**(-.4*16.017)*1e-32;T=p[1]*1e3;Bn=2*h*(c_/4.6e-6)**3/c_**2/np.expm1(14387.77/4.6/T);Om=F/Bn;R=np.sqrt(Om/np.pi)*D;L=4*np.pi*R**2*5.670374e-8*T**4;return R/6.957e8,L/3.828e26,Om*D**2/(1.495978707e11)**2
for e in(0,1,2,None):
    q=z if e is None else z[z.ep==e];b,P,R,c=bbfit(q);X=np.array([phys(p) for p in R]);x=phys(b)
    print("epoch",E[e] if e is not None else "all",f"n={len(q)} A0.9={b[0]:.3f} T={b[1]*1e3:.0f} [{P[0,1]*1e3:.0f},{P[2,1]*1e3:.0f}] K excess(4.6um)={b[2]:.3f} [{P[0,2]:.3f},{P[2,2]:.3f}] chi2/n={c:.2f} R={x[0]:.2f} Rsun L={x[1]:.4f} [{np.percentile(X[:,1],16):.4f},{np.percentile(X[:,1],84):.4f}] Lsun area={x[2]*1e3:.3f}e-3 AU2")
    out[str(e)]=dict(T=[round(v*1e3) for v in(b[1],P[0,1],P[2,1])],ex=[round(v,3) for v in(b[2],P[0,2],P[2,2])],A=round(b[0],3),L=[round(v,5) for v in(x[1],*np.percentile(X[:,1],[16,84]))],R=[round(v,2) for v in(x[0],*np.percentile(X[:,0],[16,84]))],area=x[2])
print("photosphere at 4.6um uJy",phot(4.6)*10**(-.4*16.017))
for s in ctl:
    q=rel(s,[u for u in ctl if u!=s]);l=q.lam.values;m=(10**(-0*l));k=(B(l,900.)/phot(l))/(B(4.6,900.)/phot(4.6));w=1/np.hypot(q.er,.02);A=np.c_[np.ones(len(l)),k];ww=w.values
    for _ in range(5): c=np.linalg.lstsq(A*ww[:,None],q.r.values*ww,rcond=None)[0];zz=abs(q.r.values-A@c)*w.values;ww=w.values/np.sqrt(1+(zz/4)**2)
    out.setdefault("ctl",[]).append((int(s),round(float(G[s]),2),round(float(c[1]/c[0]),3)))
print("controls: 900 K excess at 4.6um",out["ctl"]);json.dump(out,open("spx_fit.json","w"));z.to_csv("spx_target_rel.csv",index=False)
