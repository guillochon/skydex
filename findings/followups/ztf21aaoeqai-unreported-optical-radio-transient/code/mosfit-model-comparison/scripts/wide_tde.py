"""Does the TDE model fit if its default parameter limits are widened? Differential evolution on the peak likelihood, wide and default limits."""
import os,sys,json
for v in ('NUMEXPR_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import numpy as np,warnings,models as m; warnings.filterwarnings('ignore')
from scipy.optimize import differential_evolution,minimize
W=dict(bhmass=('log',1e4,1e9),b=('lin',0,2),efficiency=('log',1e-5,.4),Tviscous=('log',1e-3,1000),lphoto=('lin',0,8),Rph0=('log',1e-4,1e8))
o={}
from pool import cube
src=[np.load(f'../out/{f}.npz',allow_pickle=True) for f in ('fits/H_tde','fits_v2/is_pool_tde')]
for tag,ov in (('default',{}),('wide',W)):
    F=m.Fit('tde',zprior='flat',override=ov,tag='wt'+tag); best=(-1e300,None); f=lambda u:-max(F.like(F.prior(np.clip(u,1e-6,1-1e-6))),-1e6)
    for sd in range(3):
        r_=np.random.default_rng(sd); X=np.vstack([np.vstack([d['samples'][np.argmax(d['logl'])][None],d['samples'][r_.choice(len(d['w']),29,p=d['w'])]]) for d in src])
        r=differential_evolution(f,[(0,1)]*F.ndim,init=cube(F,X),maxiter=300,seed=sd,tol=1e-6,polish=False,mutation=(.4,.9),recombination=.8)
        r=minimize(f,r.x,method='Nelder-Mead',options=dict(maxfev=3000,xatol=1e-4,fatol=1e-2)); p=F.prior(np.clip(r.x,1e-6,1-1e-6)); L=F.like(p); print(tag,sd,round(L,2),round(F.chi2(p),1),{k:float(f'{v:.4g}') for k,v in zip(F.names,p)},flush=True)
        if L>best[0]: best=(L,p,F.chi2(p))
    o[tag]=dict(maxlogl=best[0],chi2=best[2],best=dict(zip(F.names,map(float,best[1]))))
json.dump(o,open(m.ROOT+'/out/wide_tde.json','w'),indent=1)
