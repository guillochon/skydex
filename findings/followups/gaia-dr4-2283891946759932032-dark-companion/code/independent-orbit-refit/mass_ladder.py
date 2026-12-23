import sys
import combined as comb;from combined import *;import sampler as fast,json
from scipy.optimize import minimize
raw['w']+=.0533*raw['pf'];o={}
for nm,D in(('all',combo(raw,('ps1','ztf'))),('gaia',gaia_data(raw))):
    A=fast.pack(D);r={}
    for M in(1.4,2.,2.5,3.,4.,5.,7.,12.,25.):
        s,l,a=fast.run(D,seed=3,N=40,burn=3000,n=400,thin=10,seeds=15000,fixM=M);i=np.unravel_index(l.argmax(),l.shape);x=s[i]
        best=-l.max();f=lambda q:-fast.ll1(np.r_[q[:3],np.log(M),q[3:]],*A);q=np.delete(x,3)
        for _ in range(2):m=minimize(lambda z:min(f(z),1e9),q,method='Nelder-Mead',options=dict(maxiter=3000,xatol=1e-5,fatol=1e-4));q=m.x
        r[M]=2*min(best,m.fun)
    lo=min(r.values());o[nm]={k:round(v-lo,2) for k,v in r.items()};print(nm,o[nm],flush=True)
json.dump(o,open('ladder.json','w'))
