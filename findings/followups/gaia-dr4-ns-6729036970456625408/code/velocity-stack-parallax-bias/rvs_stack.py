"""Coherent use of faint Gaia DR4 RVS epoch spectra: chi2 of a template against each transit on a velocity grid, then summed along a predicted orbit.
Needs two EPOCH_SPECTRUM_RVS csv files from the Gaia DataLink server (RELEASE 'Gaia DR4'): the target and the template star 6729565732476172800 (velocity -28.55 km/s).
Usage: python rvs_stack.py target.csv template.csv
A control star is run the same way; an orbit is injected into it with the inj argument of score()."""
import numpy as np,pandas as pd,os,sys
from orbit_fit import rvcurve,data,pack,run
C=299792.458;W=8460+.25*np.arange(961);VG=np.arange(-600,601,2.)
def arr(s):return np.array([np.nan if x.strip() in('NaN','null','') else float(x) for x in s.strip('()').split(',')])
def load(f):
    d=pd.read_csv(f);d=d[~d.is_contaminated.astype(bool)] if d.is_contaminated.dtype==bool else d
    return d.obs_time_rv.values/365.25+2010-2017.5,np.array([arr(x) for x in d.flux]),np.array([arr(x) for x in d.flux_error])
def template(f,rv):
    t,F,E=load(f);y=np.nansum(F/E**2,0)/np.nansum(np.where(np.isfinite(F),1/E**2,0),0);return W/(1+rv/C),y
RNG=(8478,8690)
def grids(f,T,vg=VG):
    """returns times and delta chi2 (n_epoch, n_velocity)"""
    t,F,E=load(f);k=(W>RNG[0])&(W<RNG[1]);w=W[k];z=(w-w.mean())/100;B=np.c_[np.ones(len(z)),z,z*z]
    M=np.array([np.interp(w/(1+v/C),*T) for v in vg]);out=[];keep=[]
    for i in range(len(t)):
        y,e=F[i][k],E[i][k];g=np.isfinite(y)&np.isfinite(e)&(e>0)
        if g.sum()<500:continue
        med=np.nanmedian(y[g]);g&=np.abs(y-med)<6*np.maximum(e,1.4826*np.nanmedian(np.abs(y[g]-med)));iv=1/e[g]**2;Y=y[g]
        Mg=M[:,g];Bg=B[g];N=(Mg**2@((Bg[:,:,None]*Bg[:,None,:]).reshape(-1,9)*iv[:,None])).reshape(-1,3,3);b=Mg@(Bg*(Y*iv)[:,None])
        c=(Y*Y*iv).sum()-(b*np.linalg.solve(N,b[...,None])[...,0]).sum(1)
        s=c.min()/g.sum();out.append(c/max(s,1.));keep.append(i)   # noise floor from the spectrum itself
    return t[keep],np.array(out),keep
def along(G,v,sc,gam,vg=VG):
    """chi2 surface over amplitude scale sc and systemic velocity gam"""
    st=vg[1]-vg[0];o=np.zeros((len(sc),len(gam)));n=len(v);r=np.arange(n)[:,None]
    for a,s in enumerate(sc):
        x=(gam[None,:]+s*v[:,None]-vg[0])/st;x=np.clip(x,0,len(vg)-1.001);i=x.astype(int);f=x-i
        o[a]=(G[r,i]*(1-f)+G[r,i+1]*f).sum(0)
    return o
GA=np.arange(-330,331,2.)
def lnL(G,v,beta):          # log of integral over systemic velocity
    st=2.;r=np.arange(len(v))[:,None];x=np.clip((GA[None]+v[:,None]+600)/st,0,599.99);i=x.astype(int);f=x-i;c=-.5*beta*(G[r,i]*(1-f)+G[r,i+1]*f).sum(0);m=c.max();return m+np.log(np.exp(c-m).sum()*st)
def lse(a):a=np.array(a);m=a.max();return m+np.log(np.exp(a-m).mean())
def curves(t,X):V=np.array([rvcurve(q,t) for q in X]);return V-V.mean(1,keepdims=True)
def score(G,V,beta=1.,inj=None):
    """inj: velocity curve added to the star (spectra shifted), done exactly on the grid"""
    o=0 if inj is None else inj
    n=lnL(G,-o*np.ones(G.shape[0]),beta);a=[lnL(G,v-o,beta) for v in V];b=[lnL(G,-v-o,beta) for v in V];return lse(a+b)-n,lse(a)-n,lse(b)-n
if __name__=='__main__':
    post,_=run(pack(data()));X=post.reshape(-1,10);X=X[np.random.default_rng(0).choice(len(X),250,replace=False)]
    t,G,_=grids(sys.argv[1],template(sys.argv[2],-28.550648));print(len(t),'spectra; ln(orbit/constant): both signs %.2f, one sign %.2f, other sign %.2f'%score(G,curves(t,X),.5))
