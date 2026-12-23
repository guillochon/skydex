"""Blind recovery: simulate each class from a template left out of the library, with the real errors."""
import sys,gfit
from gfit import *
gfit.PHA=np.arange(-20,131,3.);gfit.AVI=np.arange(0,31,4);gfit.AVV=gfit.AVI/10.
import fit
SUB=[k for k,m in enumerate(M) if m['name'] not in('snana-2006ix',) and not(m['cls']=='TDE' and k%3) and not(m['cls']=='SLSN-I' and k%2) and not(m['cls']=='IIP' and k%2==0 and 'nugent' not in m['name'])]
fam=['II','Ib/c','Ia','TDE'];i,n=int(sys.argv[1]),int(sys.argv[2]);out=[]
for t in range(i,32,n):
    c=fam[t%4];rng=np.random.default_rng(100+t);pool=[k for k,m in enumerate(M) if GR[m['cls']]==c and m['name']!='nugent-hyper']
    for _ in range(4000):
        k=rng.choice(pool);d=dict(ph=np.array([rng.uniform(20,70)]),dt=np.array([rng.uniform(66,92)]),av=np.array([min(rng.exponential(.6),3) if c!='TDE' else rng.uniform(.5,2.5)]),ca=np.zeros(1),muA=np.array([7.8*np.exp(rng.normal(0,.3))]),muB=np.array([4.9*np.exp(rng.normal(0,.5))]),muC=np.ones(1),lum=np.ones(1))
        p=fit.predict(L[k],d,D)[0]
        if p[3]<=0:continue
        p=p*150/p[3]      # scaled to the observed F210M flux of A
        if 90<p[0]<220 and p[1]<40 and 60<p[7]<300:break   # must look like this event: September A only, both in January
    else:continue
    y=p*np.exp(rng.normal(0,.12,10))+rng.normal(size=10)*np.array([np.hypot(o[4],o[5]*q) for o,q in zip(D,p)])
    F=Fit(obs=[(*o[:3],v,o[4],o[5]) for o,v in zip(D,y)]);ks=[q for q in SUB if M[q]['name']!=M[k]['name']]
    e=pd.DataFrame(dict(cls=[GR[M[q]['cls']] for q in ks],lnZ=[F.template(q)[0] for q in ks]));b=bycls(e).sort_values(ascending=False)
    out.append((c,M[k]['name'],b.index[0],round(b[c]-b.drop(c).max(),2)));print(*out[-1],dict(b.round(1)),flush=True)
