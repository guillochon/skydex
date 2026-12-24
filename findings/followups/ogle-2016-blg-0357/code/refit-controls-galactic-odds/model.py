"""Joint OGLE-IV I + Gaia DR4 G + Gaia along-scan model: heliocentric point-lens event with parallax.
Magnitude residuals; OGLE noise = white + Ornstein-Uhlenbeck (correlated) term, whitened exactly in O(N)."""
import numpy as np,pandas as pd
from numba import njit
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares,minimize
T0=2457490.; KAPPA=8.144
O=pd.read_csv('ogle.csv');P=pd.read_csv('phot.csv');A=pd.read_csv('astro.csv')
to=O.jd.values-T0; mo=O.mag.values-14.7; eo=O.err.values; On,Oe=O.pn.values,O.pe.values
tg=P.jd.values-T0; mg=-2.5*np.log10(P.f.values)+2.5*np.log10(np.median(P.f)); eg=1.0857*P.e.values/P.f.values; Gn,Ge=P.pn.values,P.pe.values
ta=A.jd.values-T0; sp,cp=np.sin(A.psi.values),np.cos(A.psi.values); An,Ae=A.pn.values,A.pe.values; w=A.w.values; ew=A.e.values
Tyr=(A.jd.values-2457936.875)/365.25; M5=np.c_[sp,cp,A.plx.values,Tyr*sp,Tyr*cp]
@njit(cache=True)
def traj(t,pn,pe,t0,u0,tE,pN,pE):
    p=np.sqrt(pN*pN+pE*pE)+1e-12; n0,n1=pN/p,pE/p; s=(t-t0)/tE      # n = direction of lens relative to source
    return -s*n0+u0*n1-p*pn, -s*n1-u0*n0-p*pe                        # source minus lens, Einstein radii (N,E)
@njit(cache=True)
def amag(uN,uE):
    u2=uN*uN+uE*uE; return (u2+2)/np.sqrt(u2*(u2+4)),u2
def kernel(t,a,tau,b=0.,taub=200.):
    d=np.abs(t[:,None]-t); K=a*np.exp(-d/tau)
    return K+b*np.exp(-d/taub) if b>0 else K
class Fit:
    def __init__(s,mo=mo,mg=mg,w=w,jo=.004,a=0.,tau=30.,jg=.004,ja=0.,b=0.,taub=200.,slope=False,mask=None,season=False):
        s.mo,s.mg,s.w=mo,mg,w; s.jo,s.a,s.tau,s.jg,s.ja,s.b,s.taub=jo,a,tau,jg,ja,b,taub; s.key=None; s.k=np.ones(len(to),bool) if mask is None else mask
        c=[np.ones(len(to))]
        if slope: c.append(to/1000)
        if season:
            y=np.floor((to+T0-2451545)/365.25); c=[(y==q)*1. for q in np.unique(y[s.k])]
        s.C=np.array(c).T[s.k]; s.t=to[s.k]
    def white(s):
        k=(s.jo,s.a,s.tau,s.b,s.taub)
        if s.key!=k:
            K=kernel(s.t,s.a,s.tau,s.b,s.taub); K[np.diag_indices(len(s.t))]+=eo[s.k]**2+s.jo**2
            L=np.linalg.cholesky(K); s.ld=2*np.log(np.diag(L)).sum(); s.Li=solve_triangular(L,np.eye(len(L)),lower=True); s.key=k
            B=s.Li@s.C; s.B=B; s.Pj=np.linalg.solve(B.T@B,B.T)
        return s.Li
    def phot(s,x,full=False):
        t0,u0,l,pN,pE,gi,gg=x[:7]; tE=np.exp(l); L=s.white()
        A1=amag(*traj(s.t,On[s.k],Oe[s.k],t0,u0,tE,pN,pE))[0]; y=s.mo[s.k]+2.5*np.log10((1-gi)*A1+gi)
        z=L@y; ld=s.ld; c=s.Pj@z; ro=z-s.B@c
        A2=amag(*traj(tg,Gn,Ge,t0,u0,tE,pN,pE))[0]; yg=s.mg+2.5*np.log10((1-gg)*A2+gg); W=1/(eg**2+s.jg**2); rg=(yg-np.sum(W*yg)/W.sum())*W**.5
        if full: return ro,rg,ld-0,y-s.C@c,-np.log(W).sum(),yg-np.sum(W*yg)/W.sum(),c
        return ro,rg
    def kern(s,x,lum=False):
        t0,u0,l,pN,pE,gi,g=x[:7]; uN,uE=traj(ta,An,Ae,t0,u0,np.exp(l),pN,pE); a,u2=amag(uN,uE); d=uE*sp+uN*cp
        if lum: return (((1-g)*a*(1+1/(u2+2)))/((1-g)*a+g)-1)*d      # blend = the lens itself
        return (1-g)*a/((1-g)*a+g)*d/(u2+2)                          # blend at source position
    def ast(s,x,lum=False,th=None):
        """linear solve; returns residuals, thE, sigma, log det of the fit"""
        k=s.kern(x,lum); W=1/np.hypot(ew,s.ja); y=s.w
        if th is None: M=np.c_[M5,k]
        else: M=M5; y=y-th*k
        B=M*W[:,None]; N=np.linalg.inv(B.T@B); c=N@(B.T@(y*W)); r=y*W-B@c
        return r,(c[5] if th is None else th),(N[5,5]**.5 if th is None else 0),2*np.log(1/W).sum(),c
    def res(s,x,ast=True,lum=False):
        r=s.phot(x); return np.concatenate(r+((s.ast(x,lum)[0],) if ast else ()))
LO=np.array([-40,-1.,np.log(35),-1.5,-1.5,-.3,-.3]);HI=np.array([40,1.,np.log(120),1.5,1.5,.5,.5]);SC=np.array([.1,.01,.02,.03,.02,.02,.02])
def best(F,sgn,ast=True,lum=False,n=6,seed=0,fix=None,starts=None):
    """fix: dict index->value (e.g. zero parallax)"""
    r=np.random.default_rng(seed); B=None; lo,hi=LO.copy(),HI.copy(); fix=fix or {}
    lo[1],hi[1]=(1e-3,1) if sgn>0 else (-1,-1e-3); fr=[i for i in range(7) if i not in fix]
    for i in range(n):
        x=np.array([r.normal(0,1),sgn*r.uniform(.2,.28),np.log(r.uniform(55,65)),r.normal(0,.15 if i%2 else .04),r.normal(.05,.05),.05,.05])
        if starts is not None and i<len(starts): x=np.array(starts[i],float)
        for k,v in fix.items(): x[k]=v
        def fun(v,x=x): z=x.copy(); z[fr]=v; return F.res(z,ast,lum)
        q=least_squares(fun,np.clip(x[fr],lo[fr]+1e-9,hi[fr]-1e-9),bounds=(lo[fr],hi[fr]),x_scale=SC[fr],max_nfev=80)
        z=x.copy(); z[fr]=q.x
        if B is None or 2*q.cost<B[0]: B=(2*q.cost,z,q)
    return B
def lnnoise(F,x):
    ro,rg,ld,_,lg,_,_=F.phot(x,True); return -.5*((ro**2).sum()+ld), -.5*((rg**2).sum()+lg)
def tune(F,x,gp=True):
    """maximum-likelihood noise terms at fixed event model"""
    def f(p): F.jo,F.a,F.tau=np.exp(p[0]),np.exp(2*p[1]),np.exp(p[2]); return -lnnoise(F,x)[0]
    def f0(p): F.jo,F.a=np.exp(p[0]),0.; return -lnnoise(F,x)[0]
    if gp:
        B=min((minimize(f,[np.log(.003),np.log(.005),np.log(t)],method='Nelder-Mead',options=dict(maxiter=400)) for t in (3,20,100)),key=lambda q:q.fun); f(B.x)
    else: B=minimize(f0,[np.log(.005)],method='Nelder-Mead'); f0(B.x)
    def g(p): F.jg=np.exp(p[0]); return -lnnoise(F,x)[1]
    q=minimize(g,[np.log(.005)],method='Nelder-Mead'); g(q.x); return -B.fun
