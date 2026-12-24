"""Joint light-curve + along-scan model (heliocentric PSPL + parallax), with linear parameters solved exactly.
Neighbour options: 'photocentre' = full flux-weighted shift; 'lsf' = Lindegren (2022) line-spread bias, 90 mas resolution."""
import os; os.chdir(os.path.dirname(os.path.abspath(__file__)))   # data files sit next to the scripts
import numpy as np,pandas as pd,sys,os
from numba import njit
D=os.environ.get('IZ_DATA','.')
P=pd.read_csv(D+'/phot.csv');A=pd.read_csv(D+'/astro.csv')
T0=2457616.5; KAPPA=8.144
tp=P.jd.values-T0; f=P.f.values/P.f.median(); ef=P.e.values/P.f.median(); Pn,Pe=P.pn.values,P.pe.values
ta=A.jd.values-T0; sp,cp=np.sin(A.psi.values),np.cos(A.psi.values); An,Ae=A.pn.values,A.pe.values
w=A.w.values; ew=A.e.values
Tyr=(A.jd.values-2457936.875)/365.25
M5=np.c_[sp,cp,A.plx.values,Tyr*sp,Tyr*cp]
@njit(cache=True)
def traj(t,pn,pe,t0,u0,tE,pN,pE):
    # n = lens-minus-source direction (North, East) = pi_E/|pi_E|; source moves along -n relative to the lens
    p=np.sqrt(pN*pN+pE*pE)+1e-12; n0,n1=pN/p,pE/p
    s=(t-t0)/tE
    # perpendicular: rotate; u0>0 when the lens passes the source on its right as in Gould (2004)
    uN=-s*n0+u0*n1-p*pn; uE=-s*n1-u0*n0-p*pe
    return uN,uE
@njit(cache=True)
def amag(uN,uE):
    u2=uN*uN+uE*uE
    return (u2+2)/np.sqrt(u2*(u2+4)),u2
@njit(cache=True)
def lsf(fr,eta,res):
    out=np.empty_like(eta)
    for i in range(len(eta)):
        xi=eta[i]/res; r=fr[i]
        if abs(xi)<=0.1: out[i]=r/(1+r)*eta[i]
        elif abs(xi)<=3-r:
            x=0.
            for _ in range(60):
                y=r*xi/(r+np.exp(.5*xi*xi-xi*x))
                if abs(y-x)<1e-6: break
                x=y
            out[i]=res*x
        else: out[i]=0.
    return out
class Fit:
    def __init__(s,f=f,w=w,ef=ef,ew=ew,kp=None,ka=None,mp=None,ma=None):
        s.f,s.w,s.ef,s.ew=f,w,ef,ew
        s.mp=np.ones(len(f),bool) if mp is None else mp; s.ma=np.ones(len(w),bool) if ma is None else ma
    def parts(s,x,nb=None,lum=False,full=False,res=90.):
        """x=(t0,u0,lntE,piN,piE,fblend[,dE,dN]); nb None: blend unresolved/no shift."""
        t0,u0,l,pN,pE,g=x[:6]; tE=np.exp(l)
        uN,uE=traj(tp,Pn,Pe,t0,u0,tE,pN,pE); a,_=amag(uN,uE); m=(1-g)*a+g
        W=s.mp/s.ef**2; F0=np.sum(W*m*s.f)/np.sum(W*m*m); rp=(s.f-F0*m)/s.ef
        uN,uE=traj(ta,An,Ae,t0,u0,tE,pN,pE); a,u2=amag(uN,uE)
        fr=g/((1-g)*a)
        if lum: k=(((1-g)*a*(1+1/(u2+2)))/((1-g)*a+g)-1)*(uE*sp+uN*cp)   # relative to source
        else: k=(uE*sp+uN*cp)/(u2+2)
        y=s.w
        if nb is not None:
            eta=x[6]*sp+x[7]*cp
            y=y-(lsf(fr,eta,res) if nb=='lsf' else fr/(1+fr)*eta)
        M=np.c_[M5,k]; W=s.ma/s.ew; c,*_=np.linalg.lstsq(M*W[:,None],y*W,rcond=None); ra=(y-M@c)/s.ew
        if full:
            cov=np.linalg.inv((M*W[:,None]).T@(M*W[:,None])); return rp,ra,c,cov,F0
        return rp*s.mp,ra*s.ma,c
    def chi(s,x,**k):
        rp,ra,c=s.parts(x,**k); return (rp**2).sum(),(ra**2).sum(),c
