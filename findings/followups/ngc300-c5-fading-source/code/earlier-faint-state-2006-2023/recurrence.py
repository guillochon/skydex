#!/usr/bin/env python3
"""Which strictly periodic light curves fit c5? Log-flux cosine of free phase, maximum and amplitude against flux relative to 2014-06-30.
Reads nightly.json next to this file. A period is 'allowed' if chi2 < dof + 3*sqrt(2 dof)."""
import json,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__));N=json.load(open(H+'/nightly.json'))['nights']
def run(joint=True,drop=None):
    k='c5' if joint else 'single';S=[o for o in N if o['band']!='V' and (drop is None or abs(o['mjd']-drop)>1)]
    t=np.array([56838.]+[o['mjd'] for o in S]);f=np.array([1.]+[o[k]/o['F2014'] for o in S]);e=np.array([.05]+[max(o[k+'_err'],o['star_mad'])/o['F2014'] for o in S])
    const=min(np.sum(((f-c)/e)**2) for c in np.linspace(0,1.2,121));P=1/np.arange(1/3000,1/150,1/40000);q=[]
    mx,A,ph=np.meshgrid([1.,1.2,1.5,2.],[.2,.4,.7,1.,1.5],np.arange(60)/60,indexing='ij');mx,A,ph=[v.ravel()[:,None] for v in(mx,A,ph)]
    for p in P:q.append((((f-mx*10**(A*(np.cos(2*np.pi*((t-56838)/p-ph))-1)))/e)**2).sum(1).min())
    q=np.array(q);dof=len(t)-4;ok=q<dof+3*np.sqrt(2*dof);return t,const,P,q,dof,ok
out={}
for nm,kw in dict(joint={},single=dict(joint=False),joint_without_2014_12_z=dict(drop=57002.15)).items():
    t,c,P,q,dof,ok=run(**kw);edges=[(150,300),(300,400),(400,600),(600,800),(800,1000),(1000,1500),(1500,2000),(2000,3001)]
    fr={f'{a}-{min(b,3000)} d':round(float(ok[(P>=a)&(P<b)].mean()),2) for a,b in edges}
    out[nm]=dict(points=len(t),constant_chi2=round(float(c),1),dof_constant=len(t)-1,best_period_d=round(float(P[q.argmin()])),best_chi2=round(float(q.min()),1),dof=dof,allowed_fraction=fr);print(nm,json.dumps(out[nm]))
json.dump(out,open(H+'/recurrence.json','w'),indent=1)
