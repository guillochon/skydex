import sys,json,numpy as np,pandas as pd
from gaia_fit import *;from predict import pf;import sampler as S
def rows(R,shared,off):
    """ground epochs -> rows; one shared offset per group in `off` (name -> prior width, mas)"""
    n=len(R);t=R.t.values;o,z=np.ones(n),np.zeros(n);pa,pd_=pf(t);t=t-2017.5
    L=[np.r_[o,z],np.r_[z,o],np.r_[t,z],np.r_[z,t]];w=[]
    for k,s in off.items():
        m=R.sv.str.startswith(k).values*1.;L+=[np.r_[m,z],np.r_[z,m]];w+=[s,s]
    return np.r_[t,t],np.r_[o,z],np.r_[z,o],np.r_[pa,pd_],np.r_[R.x,R.y],np.r_[R.ex,R.ey],np.column_stack(L),w
def joint(d,parts,extra=None,ew=()):
    G=gaia_data(d);k=0 if extra is None else extra.shape[1];b=[(G.t,G.ce,G.cn,G.pf,G.y,G.sig,G.L)];wid=[];n0=len(d)
    R=pd.concat([p[0] for p in parts]) if parts else None
    if parts:
        off={a:c for p in parts for a,c in p[1].items()};g=rows(R,None,off);wid=g[7];b.append(g[:7])
    q=len(wid);L=np.zeros((sum(len(x[0]) for x in b),4+q+k));L[:n0,:4]=G.L
    if k:L[:n0,4+q:]=extra
    if parts:L[n0:,:4+q]=b[1][6]
    return Data(*[np.concatenate([x[i] for x in b]) for i in range(6)],L,[100,100,50,50.]+list(wid)+list(ew),np.arange(len(L))<n0)
def lsq(D,extra=None,jit=.06):
    X=np.column_stack([D.L,D.pf]+([] if extra is None else [extra]));s=np.hypot(D.sig,np.where(D.isg,jit,0));H=(X/s[:,None]).T@(X/s[:,None])+np.diag(1/np.r_[np.array(D.wid),10,np.full(X.shape[1]-D.L.shape[1]-1,1e3)]**2);y=D.y/s;c=(X/s[:,None]).T@y;q=np.linalg.solve(H,c);return y@y-c@q,q
def orbit_chi2(D,extra=None):
    from scipy.optimize import minimize
    def f(q):
        P,e,tp=np.exp(q[0]),q[1],q[2]
        if not(1<P<300 and 0<=e<.97):return 1e9
        E=kep(2*np.pi*(D.t-tp)/P,e);X=np.cos(E)-e;Y=np.sqrt(1-e*e)*np.sin(E);return lsq(D,np.column_stack([X*D.cn,X*D.ce,Y*D.cn,Y*D.ce]))[0]
    return min((minimize(f,[np.log(P),e,-2.3],method='Nelder-Mead',options=dict(maxiter=700)) for P in(6,9,14,22) for e in(.4,.65)),key=lambda r:r.fun)
