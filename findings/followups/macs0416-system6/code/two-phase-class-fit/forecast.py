"""Posterior samples -> third-image check and forecasts."""
import sys
from gfit import *
d=pd.read_csv('evidence_default.csv');nc=d.groupby('cls').k.transform('size')
RATE={'II':3.3e-4,'IIn':3e-5,'Ib/c':1.3e-4,'Ia':6e-5,'Ia (super-C)':6e-7,'SLSN-I':1e-7,'TDE':5e-7}
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 5)
F=Fit();S={}
for c,g in d.groupby('cls'):
    w=np.exp(g.lnZ-g.lnZ.max());w/=w.sum();N=4000;n=rng.multinomial(N,w);o=[F.sample(k,m,rng) for k,m in zip(g.k,n) if m>0]
    S[c]={a:np.concatenate([x[a] for x in o]) for a in o[0]}
def flux(s,site,mjd,b,ca=0,muC=0):
    ph=s['ph']-(s['dt']/(1+Z) if site=='B' else 0)+(mjd-TJ+(ca if site=='C' else 0))/(1+Z)
    amp=np.exp({'A':s['lsA'],'B':s['lsB'],'C':s['lum']+np.log(muC) if site=='C' else 0}[site])
    out=np.empty(len(ph));x=np.maximum(ph+90,0);av=s['av']*10
    for k in np.unique(s['k']):
        q=s['k']==k;t=L[k][...,bi[b]];i=np.clip(x[q].astype(int),0,L.shape[1]-2);f=np.clip(x[q]-i,0,1);a=np.round(av[q]).astype(int);out[q]=(1-f)*t[i,a]+f*t[i+1,a]
    out[ph<-90]=0;return out*amp
hst=pd.read_csv('hst_phot.csv')
Cc=hst[(hst.src=='C')&(hst.rad==.15)&hst.visit.isin(['idm92a030','idm92a040','idm92a050','idm92e030','idm92e040','idm92e050'])]
print(Cc[['band','date','mjd','nJy','scatter']].round(2).to_string())
from astropy.time import Time
E=[('2026-07-06','f140w'),('2026-08-12','f140w'),('2026-12-07','f150w'),('2026-12-07','f200w'),('2026-12-07','f277w'),('2026-12-07','f356w'),('2027-07-15','f150w'),('2027-07-15','f277w'),('2027-07-15','f356w')]
rows=[]
CA={'Caminha17':2153,'Bergamini19':2249,'Bergamini21':2050,'Bergamini23':2046,'CANUCS':1896}
for c,s in S.items():
    r=dict(cls=c)
    for t,b in E:
        for site in 'AB':
            r[f'{t} {b} {site}']='%.0f (%.0f-%.0f)'%tuple(np.percentile(flux(s,site,Time(t).mjd,b),[50,16,84]))
    r['phaseA']='%.0f (%.0f-%.0f)'%tuple(np.percentile(s['ph'],[50,16,84]));r['MB']='%.1f (%.1f %.1f)'%tuple(-np.percentile(s['lum'],[50,84,16])/.921)
    r['AV']='%.1f (%.1f-%.1f)'%tuple(np.percentile(s['av'],[50,16,84]))
    r['sAsB']='%.2f (%.2f-%.2f)'%tuple(np.percentile(np.exp(s['lsA']-s['lsB']),[50,16,84]))
    mu=3.45*np.exp(rng.normal(0,.2,len(s['ph'])))
    for m,ca in CA.items():
        ca2=ca+rng.normal(0,30,len(mu));l=0;l0=0;p3=0;
        for q in Cc.itertuples():
            p=flux(s,'C',q.mjd,q.band,ca2,mu);l=l-.5*(p-q.nJy)**2/q.scatter**2;l0=l0-.5*q.nJy**2/q.scatter**2
            if q.band=='f125w':r[f'C {m} {q.date} f125w']='%.0f (%.0f-%.0f)'%tuple(np.percentile(p,[50,16,84]))
        r[f'lnBF_C {m}']=round(np.log(np.mean(np.exp(l)))-l0,2)
    rows.append(r)
T=pd.DataFrame(rows).set_index('cls').T;T.to_csv('forecast.csv');pd.set_option('display.width',250);print(T.to_string())
