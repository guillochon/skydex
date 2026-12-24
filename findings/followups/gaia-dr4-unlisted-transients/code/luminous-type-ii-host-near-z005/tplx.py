# collect OSC spectra into rest-frame templates with phase from explosion/discovery, extended by blackbody tails
import json,glob,os,numpy as np
from astropy.time import Time
T=[]
for f in sorted(glob.glob('osc/*.json')):
    n=os.path.basename(f)[:-5];d=list(json.load(open(f,encoding='utf8')).values())[0]
    g=lambda k:(d.get(k) or [{'value':None}])[0]['value']
    if g('redshift') is None:continue
    z=float(g('redshift'));ds=[x for x in(g('discoverdate'),g('maxdate')) if x];t0=min(Time(x.replace('/','-')+('' if x.count('/')==2 else '-15')).mjd for x in ds)
    eb=float(g('ebv') or 0)
    for x in d.get('spectra',[]):
        try:
            a=np.array([[float(v) for v in r[:2]] for r in x['data']]);t=float(x['time'])
            if x.get('deredshifted'):zz=0
            else:zz=z
            if a[0,0]>4400 or a[-1,0]<7400 or len(a)<100:continue
            w=a[:,0]/10/(1+zz);fl=a[:,1]
            if not np.isfinite(fl).all() or np.median(fl)<=0:continue
            gr=np.arange(300,1000,1.);h=np.interp(gr,w,np.convolve(fl,np.ones(5)/5,'same'),left=np.nan,right=np.nan);h/=np.nanmedian(h)
            T.append((n,g('claimedtype'),z,(t-t0)/(1+z),eb,h))
        except Exception as e:pass
np.save('tplx.npy',np.array(T,dtype=object),allow_pickle=True)
import collections;c=collections.Counter((t[0],t[1]) for t in T);print(len(T),dict(c))
