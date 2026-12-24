"""Simulated light curves at the real epochs and errors, from the best-fitting parameters of three models."""
import csv,json,os,sys,numpy as np,models as m
rng=np.random.default_rng(11)
for k in ('ni','csm_shell','tde'):
    J=dict(best=json.load(open(f'{m.ROOT}/data/inj_truth.json'))[k]); F=m.Fit(k,tag='inj'+k); p=np.array([J['best'][n] for n in F.names]); f,_=F.flux(p)
    s=np.hypot(F.e,.03*f); y=f+s*rng.standard_normal(len(f))
    w=csv.writer(open(f'{m.ROOT}/data/inj_{k}.csv','w',newline='')); w.writerow(['mjd','band','flux','err']); w.writerows([(t,b,round(a,4),e) for t,b,a,e in zip(F.t,F.b,y,F.e)]); print(k,J['best'],float(f.max()))
