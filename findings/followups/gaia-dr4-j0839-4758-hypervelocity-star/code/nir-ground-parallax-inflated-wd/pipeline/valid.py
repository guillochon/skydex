"""Validation: run the same template test on ordinary faint field stars; and K-dwarf-only limits for the target."""
import cmpt,cmpt2,numpy as np
from cmpt import *
S={}
for f in('disc','halo'):
    s=load(f't_{f}.csv');MG=s['gm']+5*np.log10(s['parallax']/100);k=np.isfinite(MG)&(MG>3.)&(MG<13);S[f]={n:v[k] for n,v in s.items()}
A={n:np.concatenate([S['disc'][n],S['halo'][n]]) for n in S['disc']}
MG=A['gm']+5*np.log10(A['parallax']/100)
c,a=chi(A)
for lo,hi in((3,6),(6,9),(9,13)):
    k=(MG>lo)&(MG<hi);o=[]
    for sc in(.7,1.,1.3):
        q=cmpt2.tied({n:v[k] for n,v in A.items()},sc)[0];o.append(round(float(q.min()),1))
    print('target: M_G %d-%d best chi2 free Av %.1f, dust-tied x0.7/1/1.3'%(lo,hi,c[k].min()),o)
wd=load('t_wd.csv')
c0=c.min();rng=np.random.default_rng(3)
from comb import M
k=np.where((gm>19.5)&(gm<20.5)&(nn>3)&(M['J'][0]>5*M['J'][1])&(M['H'][0]>5*M['H'][1])&(M['Ks'][0]>4*M['Ks'][1])&(bprp>1.2)&(bprp<2.1)&(np.arange(len(gm))!=i))[0]
print('eligible',len(k));k=rng.choice(k,min(90,len(k)),False);o=[]
i0=i
sub_=rng.choice(len(A['gm']),2500,False);B={n:v[sub_] for n,v in A.items()}
for j in k:
    cmpt.i=j;cmpt.tg.update(G=gm[j],BR=bprp[j],J=mag['J'][j],H=mag['H'][j],K=mag['Ks'][j]);x=chi(B)[0].min();w=chi(wd)[0].min();o.append((x,w,bprp[j],gm[j]-mag['Ks'][j]))
o=np.array(o);print('field stars: best dwarf chi2 percentiles 50/84/95/100',np.percentile(o[:,0],[50,84,95,100]).round(1),'frac>=target best',(o[:,0]>=c0).mean(),'target',round(c0,1))
print('field: WD fits better than dwarf',(o[:,1]<o[:,0]).mean());np.save('valid.npy',o)
