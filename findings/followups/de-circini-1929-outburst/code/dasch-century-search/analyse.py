"""Candidate events, false-alarm rate from 400 control positions, and eruption recovery / recurrence limits."""
import json,sys,numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(2003)
R=[json.loads(l) for l in open(sys.argv[1] if len(sys.argv)>1 else 'results4.jsonl')]
ok=sorted([r for r in R if r['status']=='ok' and r['ctrl_n']>=300],key=lambda r:r['mjd'])
T=np.array([r['mjd'] for r in ok]); yr=2000+(T-51544.5)/365.25; thr=np.array([r['thr'] for r in ok]); X=np.array([r['stat'] for r in ok])/thr
C=np.zeros((len(ok),400))
for i,r in enumerate(ok):
    for j,x in r['ctrl']: C[i,j]=x/r['thr']
WIN=30.
def events(x,FA,FB):
    """rule: two plates >FA*thr within WIN days, or one plate >FB*thr. Returns list of (first,last,n,max)"""
    k=np.where(x>FA)[0]; ev=[]; 
    if len(k)==0: return ev
    g=np.split(k,np.where(np.diff(T[k])>WIN)[0]+1)
    for q in g:
        if len(q)>=2 or x[q].max()>FB: ev.append((T[q[0]],T[q[-1]],len(q),float(x[q].max()),q))
    return ev
print('plates',len(R),'usable',len(ok),'nights',len(np.unique(np.floor(T))),yr.min(),yr.max())
even,odd=np.arange(0,400,2),np.arange(1,400,2)
# positions with a persistent star-like source are not blank; flag from the whole-century exceedance fraction
fr=(C>1).mean(0); print('ctrl exceed frac pct',np.percentile(fr,[50,90,99,100]).round(4),'target',(X>1).mean().round(4))
best=None
for FA in (1.0,1.2,1.4,1.6,1.8,2.0):
    for FB in (1.5,2,2.5,3,4,99):
        if FB<FA: continue
        n=np.mean([len(events(C[:,j],FA,FB)) for j in even]); m=np.mean([len(events(C[:,j],FA,FB)) for j in odd]); te=events(X,FA,FB)
        print(FA,FB,'false events per position-century even/odd',round(n,3),round(m,3),'target events',[(round(2000+(e[0]-51544.5)/365.25,2),e[2],round(e[3],1)) for e in te][:12])
np.savez('arr.npz',T=T,X=X,C=C)
