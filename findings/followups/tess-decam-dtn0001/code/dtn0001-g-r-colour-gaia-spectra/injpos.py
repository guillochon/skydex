import numpy as np,phot
from astropy.table import Table
from scipy.spatial import cKDTree
# true injected fluxes: g=21.28, r=20.45 (XP zero points 30.128, 29.090) => g-r=0.830
for f,fl in(('g18',10**(.4*(30.128-21.28))),('r18',10**(.4*(29.090-20.45)))):
    z=dict(np.load(f'epsf_{f}.npz'));z['inj']=fl;np.savez(f'epsf_{f}.npz',**z);print(f,fl)
_,_,w,*_=phot.load('r18');p=Table.read('phot_r18.fits');p=p[np.isfinite(p['x'])&(p['flux']>0)]
tr=cKDTree(np.c_[p['x'],p['y']]);t=p[p['target']][0];rg=np.random.default_rng(0)
print('target neighbours (px,flux/target):',[(round(float(np.hypot(p['x'][i]-t['x'],p['y'][i]-t['y'])),1),round(float(p['flux'][i]/t['flux']),2)) for i in tr.query_ball_point([t['x'],t['y']],32)])
for s in range(3):
    P=[]
    while len(P)<45:
        q=np.array([t['x'],t['y']])+rg.uniform(-430,430,2)
        d=tr.query(q)[0]
        if q[1]>3950 or q[1]<30 or q[0]<40 or q[0]>2000 or not 13<d<19: continue
        if any(np.hypot(*(q-a))<45 for a in P): continue
        b=tr.query_ball_point(q,30)
        if max([p['flux'][i] for i in b],default=0)>40*t['flux']: continue
        P.append(q)
    P=np.array(P);ra,de=w.all_pix2world(P[:,0],P[:,1],0);np.save(f'injpos_{s}.npy',np.c_[ra,de])
