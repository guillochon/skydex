"""Simulated data sets with a true 3 (or 2.5) solar-mass companion: how often does the fit prefer a lighter one by the observed amount?"""
from prof import *;from j2 import ground;import sys,json
from concurrent.futures import ProcessPoolExecutor
use='PS1,VST2013,VIKING,KIDS,c4d'.split(',')
def mk():return Fit('gaia_epochs.csv',jit=.05,scale=1.471,ground=ground(use,8))
def one(a):
    sd,th,tb,k,sc=a;F=mk();r=np.random.default_rng(sd);z=(r.normal(size=F.n)*sc)[None]
    raw0=F.raw;base=raw0(th)
    F.raw=lambda q:raw0(q)-base+z     # data = model(th)+noise
    c3,t3=polish(F,th,[6],60);b=[polish(F,s,[],60) for s in(t3,tb)];c=min(x[0] for x in b);t=min(b,key=lambda x:x[0])[1];return c3-c,10**t[6]
if __name__=='__main__':
    m=float(sys.argv[1]);F=mk();b=np.array(json.load(open('r_all.json'))['best']);c0,tb=polish(F,b,[]);pr=profile(F,[(c0,tb)],6,np.log10([1.3,1.6,2,2.4,m] if m>2.4 else [1.3,1.6,2]).tolist());c3,t3=pr[list(pr)[-1]] if m>2.4 else pr[np.log10(2)]
    obs=c3-c0;sc=np.sqrt(max(1,c0/(F.n-F.A.shape[1]-7)))
    with ProcessPoolExecutor(3) as p:R=list(p.map(one,[(i,t3,tb,0,sc) for i in range(150)]))
    d=np.array([a for a,_ in R]);M=np.array([a for _,a in R]);print('true',10**t3[6],'P %.1f'%10**t3[0],'observed dchi2 %.1f'%obs,'noise scale %.2f'%sc,'sims reaching it %d/%d'%((d>=obs).sum(),len(d)),'dchi2 pct 50/84/97.5',np.percentile(d,[50,84,97.5]).round(1),'fitted M2 pct 2.5/16/50/84',np.percentile(M,[2.5,16,50,84]).round(2))
