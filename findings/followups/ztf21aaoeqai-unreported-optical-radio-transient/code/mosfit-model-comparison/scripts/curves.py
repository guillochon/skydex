"""Posterior light-curve draws on a dense grid for the figure -> out/curves.npz.  usage: curves.py fit_name:model ..."""
import sys,json,numpy as np,models as m
T=np.arange(59262,59352,1.5); B=('zg','zr','ac','ao'); rng=np.random.default_rng(3); out={}
for a in sys.argv[1:]:
    n,k=a.split(':'); d=np.load(f'{m.ROOT}/out/fits/{n}.npz'); idx=rng.choice(len(d['w']),60,p=d['w'])
    F=m.Fit(k,d=[(t,b,1.,1.) for t in T for b in B],tag='cv'+n); C=[]
    for i in idx: f,_=F.flux(d['samples'][i]); C.append([f[F.bi==b] for b in B])
    out[k]=np.round(np.array(C),2).astype('f4'); print(n,out[k].shape)
np.savez_compressed(m.ROOT+'/out/curves.npz',T=T,**out)
