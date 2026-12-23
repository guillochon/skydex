"""Build class library -> lib.npz"""
from models import *
import json
types={a['name']:a['type'] for a in sn.models._SOURCES.get_loaders_metadata()}
def fam(k):
    t=types.get(k,'')
    if k in('nugent-sn91bg','nugent-sn1superc'):return k
    if k in('hsiao','salt3-nir') or t=='SN Ia':return 'Ia'
    return t.replace('SN ','')
T=[];meta=[]
from concurrent.futures import ProcessPoolExecutor
def do(a):
    k,sh=a
    try:
        s=sn.get_source(k)
        if s.maxwave()*(1+Z)<FL['f444w'][0][-1]-3000 :return k,None,None,'short'
        t,c=sntable(k,sh);return k,t,c,sh
    except Exception as e:return k,None,None,repr(e)[:80]
if __name__=='__main__':
    ks=[(k,1.) for k in types if k.startswith(('snana-','nugent-','v19-'))]+[('hsiao',s) for s in(.8,.9,1.,1.1,1.2)]+[('salt3-nir',s) for s in(-2,-1,0,1,2)]
    ks=list(dict.fromkeys(ks))
    with ProcessPoolExecutor(3) as p:
        for k,t,c,sh in p.map(do,ks):
            if t is None or not np.isfinite(t).all():print('skip',k,sh);continue
            T.append(t);meta.append(dict(name=k,shape=sh,cls=fam(k),lo=c[0],hi=c[1]))
    # SLSN-I: cooling blackbodies, normalised to rest-B peak M=0 via peak scaling
    def nrm(L,Tf):
        w,=[np.linspace(3800,5000,60)];f=bb(lambda p:np.sqrt(np.maximum(L(p),1e-9)/(4*np.pi*5.6704e-5*Tf(p)**4)),Tf)(PH,w).mean(1).max()/(1+Z)
        return (-2.5*np.log10(f)+31.4-DM)
    def add(L,Tf,name,cls,byL):
        t=bbtable(L,Tf); 
        if not byL: t=t*10**(.4*nrm(L,Tf))
        T.append(t.astype('f4'));meta.append(dict(name=name,shape=1.,cls=cls,lo=-90.,hi=260.))
    for r in(15,30,50):
        for d in(1.3,2.):
            for tp,tf,tc in((15000,6500,30),(12000,5500,40),(9000,5000,40)):
                L=lambda p,r=r,d=d:1e44*np.where(p<0,np.exp(-.5*(p/r)**2)*(p>-3*r),np.exp(-np.maximum(p,0)/(r*d*1.2)))
                Tf=lambda p,a=tp,b=tf,c=tc:b+(a-b)*np.exp(-np.clip(p+10,0,None)/c)
                add(L,Tf,f'slsn_r{r}_d{d}_T{tp}','SLSN-I',False)
    for r in(8,15,30):
        for t0 in(25,50,100):
            for a,g in((12000,0),(18000,0),(28000,0),(17000,-60),(14000,60)):
                L=lambda p,r=r,t0=t0:1e44*np.where(p<0,np.exp(-.5*(p/r)**2)*(p>-3.5*r),(1+np.maximum(p,0)/t0)**(-5/3))
                Tf=lambda p,a=a,g=g:np.clip(a+g*np.clip(p,0,100),6000,40000)
                add(L,Tf,f'tde_r{r}_t{t0}_T{a}_{g}','TDE',True)   # per 1e44 erg/s
    np.save('lib.npy',np.array(T));json.dump(meta,open('lib.json','w'))
    import collections;print(collections.Counter(m['cls'] for m in meta),np.array(T).shape)
