"""Joint fit: one source, two images, free delay, free magnifications. Monte Carlo evidence per class."""
import numpy as np,json,pandas as pd,sys
from models import BANDS,Z
L=np.load("lib.npy",mmap_mode="r");M=json.load(open('lib.json'))
bi={b:i for i,b in enumerate(BANDS)}
TJ=61050.17;TH=60920.83
D=[('A','f140w',TH,151.6,18.,.12),('B','f140w',TH,2.9,16.,.12),
 ('A','f150w',TJ,61.8,6.,.07),('A','f210m',TJ,152.1,9.1,.07),('A','f300m',TJ,190.3,12.,.07),('A','f444w',TJ,134.3,8.,.07),
 ('B','f150w',TJ,83.1,6.,.07),('B','f210m',TJ,143.9,9.4,.07),('B','f300m',TJ,110.2,12.,.07),('B','f444w',TJ,74.5,7.5,.07)]
try:C=[('C',r.band,r.mjd,r.nJy,r.scatter,.07) for r in pd.read_csv('c_epochs.csv').itertuples()]
except FileNotFoundError:C=[]
MABS={'Ia':(-19.2,.4),'nugent-sn1superc':(-19.8,.4),'nugent-sn91bg':(-17.2,.6),'IIP':(-16.75,.98),'IIL':(-17.98,.9),'IIn':(-18.53,1.36),
 'Ib':(-17.45,1.12),'Ic':(-17.66,1.18),'Ib/c':(-17.6,1.2),'II-pec':(-15.7,1.),'SLSN-I':(-21.3,.7),'TDE':(None,None)}
def interp(t,ph,av):
    x=ph+90.;i=np.clip(x.astype(int),0,L.shape[1]-2);f=np.clip(x-i,0,1)[:,None]
    a=av*10;j=np.clip(a.astype(int),0,L.shape[2]-2);g=(a-j)[:,None]
    q=(1-f)*((1-g)*t[i,j]+g*t[i,j+1])+f*((1-g)*t[i+1,j]+g*t[i+1,j+1])
    q[x<0]=0;return q   # n x bands
def draw(cls,n,rng,o):
    d=dict(ph=rng.uniform(-20,130,n),                 # rest phase of A on 2026-01-10
      dt=rng.uniform(50,105,n) if o['dt'] is None else np.full(n,o['dt']),
      ca=rng.uniform(1850,2270,n),
      av=rng.uniform(0,3,n) if o['avflat'] else np.minimum(rng.exponential(.6,n),3))
    d['muA']=7.8*np.exp(rng.normal(0,np.hypot(.15,o['mla']),n));d['muB']=4.9*np.exp(rng.normal(0,np.hypot(.2,o['mlb']),n))
    d['muC']=3.45*np.exp(rng.normal(0,.2,n))
    m,s=MABS[cls]
    d['lum']=10**(rng.normal(43.7,.6,n)-44) if m is None else 10**(-.4*(rng.uniform(-23,-13,n) if o['mflat'] else rng.normal(m,s,n)))
    return d
def predict(t,d,obs):
    out=[];cache={}
    for s,b,mj,*_ in obs:
        lag={'A':0.,'B':-d['dt'],'C':d['ca']}[s]
        k=(s,mj)
        if k not in cache:cache[k]=interp(t,d['ph']+(mj-TJ+lag)/(1+Z),d['av'])*(d['lum']*d['mu'+s])[:,None]
        out.append(cache[k][:,bi[b]])
    return np.array(out).T
def run(obs,seed=1,n=60000,o={},keep=0,sel=None):
    O=dict(dt=None,avflat=False,mflat=False,mla=.25,mlb=.45,mod=.12,modir=.18);O.update(o)
    y=np.array([x[3] for x in obs]);e=np.array([x[4] for x in obs]);fl=np.array([x[5] for x in obs])
    mod=np.array([O['modir'] if x[1] in('f300m','f356w','f444w','f277w') else O['mod'] for x in obs])
    rng=np.random.default_rng(seed);res=[];post=[]
    for k,m in enumerate(M):
        if sel and not sel(m):continue
        d=draw(m['cls'],n,rng,O);p=predict(L[k],d,obs)
        s2=e**2+(fl*np.maximum(y,0))**2+(mod*p)**2
        c2=((p-y)**2/s2);ll=-.5*(c2+np.log(2*np.pi*s2)).sum(1)
        mx=ll.max();w=np.exp(ll-mx);Zv=mx+np.log(w.mean());i=ll.argmax()
        res.append(dict(cls=m['cls'],name=m['name'],shape=m['shape'],lnZ=Zv,ess=w.sum()**2/(w**2).sum(),chi2=c2[i].sum(),phA=d['ph'][i],dt=d['dt'][i],av=d['av'][i],
          muA=d['muA'][i],muB=d['muB'][i],mag=-2.5*np.log10(d['lum'][i]),extrap=bool(d['ph'][i]>m['hi'])))
        if keep:
            q=rng.choice(n,keep,p=w/w.sum());post.append((k,Zv,{a:v[q] for a,v in d.items()}))
    return pd.DataFrame(res),post
def classes(r):
    g=r.groupby('cls');return pd.DataFrame(dict(lnZ=g.lnZ.apply(lambda v:np.logaddexp.reduce(v)-np.log(len(v))),best=g.lnZ.max(),minchi2=g.chi2.min(),n=g.size(),ess=g.ess.max())).sort_values('lnZ',ascending=False)
if __name__=='__main__':
    r,_=run(D);print(classes(r).round(2));print(r.sort_values('lnZ',ascending=False).drop_duplicates('name').head(14).round(2).to_string())
