"""python fit.py job.json : one single-process dynesty run at below-normal priority."""
import os,sys,json,time
for v in ('NUMEXPR_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import numpy as np,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import models as m, dynesty
J=json.load(open(sys.argv[1])); J=J[sys.argv[2]]; name=sys.argv[2]; out=os.path.join(m.ROOT,'out','fits'); os.makedirs(out,exist_ok=True)
if os.path.exists(f'{out}/{name}.npz') and not J.get('force'): sys.exit()
m.BASE.update(J.get('base',{}))   # optional extra floating zero levels
F=m.Fit(J['model'],zprior=J.get('zprior','host'),path=os.path.join(m.ROOT,J.get('data','data/phot.csv')),bands=J.get('bands'),avscale=J.get('avscale'),override={k:tuple(v) for k,v in J.get('override',{}).items()},tag=name,cap=J.get('cap'))
rng=np.random.default_rng(J.get('seed',1)); t0=time.time()
U=[F.prior(rng.random(F.ndim)) for _ in range(20000)]; ok=1-np.mean([F.bad(p) for p in U])   # prior fraction kept by the hard CSM constraint
S=dynesty.NestedSampler(F.like,F.prior,F.ndim,nlive=J.get('nlive',400),bound='multi',rstate=rng,**({'sample':'rslice','slices':J['slices']} if 'slices' in J else {'sample':'rwalk','walks':J.get('walks',30)}))
last=[0]
def pf(r,it,nc,**k):
    if time.time()-last[0]>60: last[0]=time.time(); open(f'{out}/{name}.log','a').write(f'{time.time()-t0:.0f}s it {it} logz {r.logz:.2f} dlogz {k.get("dlogz")} maxL {r.loglstar:.2f}\n')
S.run_nested(dlogz=J.get('dlogz',.1),print_progress=True,print_func=pf)
r=S.results; w=np.exp(r.logwt-r.logz[-1]); i=np.argmax(r.logl); best=r.samples[i]
np.savez_compressed(f'{out}/{name}.npz',samples=r.samples,w=w/w.sum(),logl=r.logl,names=F.names)
s=dict(job=J,names=F.names,n=len(F.t),logz=float(r.logz[-1]-np.log(ok)),logzerr=float(r.logzerr[-1]),prior_ok=ok,maxlogl=float(r.logl[i]),best=dict(zip(F.names,map(float,best))),chi2_5pct=F.chi2(best),ess=float(w.sum()**2/(w**2).sum()),ncall=int(sum(r.ncall)),sec=time.time()-t0)
json.dump(s,open(f'{out}/{name}.json','w'),indent=1)
