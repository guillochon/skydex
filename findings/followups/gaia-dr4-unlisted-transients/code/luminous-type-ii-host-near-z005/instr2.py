import numpy as np,pandas as pd
from gaiaxpy import convert
s=pd.read_pickle('sim.pkl');print(s.attrs.keys() if s.attrs else None)
g=np.arange(0,60.01,.5)
try:
    c,p=convert(s,sampling=g,save_file=False,disable_info=True,release='dr4')
except TypeError as e:
    print(e);c,p=convert(s,sampling=g,save_file=False)
print(c.shape,list(c.columns),c.iloc[0].to_dict().keys())
D={}
for b in('bp','rp'):
    q=c[c.xp.str.lower()==b] if 'xp' in c else c
    D[b]=np.array([np.asarray(f) for f in q.flux])
cen=np.arange(330,1060,4.)
import sys;sys.path.insert(0,'s');from xpw import pw,wl
for b in D:
    A=D[b][:-1];flat=D[b][-1];print(b,A.shape,'flat max',flat.max(),'sum of lines scaled',(A.sum(0)*1e-19/(1e-18*2*np.sqrt(2*np.pi)/4)).max(),np.corrcoef(A.sum(0),flat)[0,1])
    for w in(500,656,770):
        r=A[abs(cen-w).argmin()];print(w,'peak pwl',g[r.argmax()],'disp',pw(b,w).round(2),'fwhm pwl',(r>r.max()/2).sum()*.5)
np.savez('instr.npz',g=g,cen=cen,bp=D['bp'][:-1],rp=D['rp'][:-1],fbp=D['bp'][-1],frp=D['rp'][-1])
