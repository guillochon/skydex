import requests,io,numpy as np,os
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import nnls
import photometry_fit as ph
b=np.load('bt.npz');n=int(b['n'])
D=np.load('desi.npz')
def air2vac(w):s=(1e4/w)**2;return w*(1+8.34254e-5+2.406147e-2/(130-s)+1.5998e-4/(38.9-s))
def run(w,f,iv,name,lo=3750,hi=5600,z=32.6/299792):
    e=np.arange(lo,hi,4.);k=np.digitize(w,e)
    def bn(x,wt):return np.bincount(k,x*wt,len(e)+1)[1:-1],np.bincount(k,wt,len(e)+1)[1:-1]
    iv=np.where(np.isfinite(f),iv,0);f=np.nan_to_num(f);s,W=bn(f,iv);c=(e[1:]+e[:-1])/2
    ok=W>0
    for l in [3889.8,3934.8,3969.6,4102.9,4341.7,4862.7]:ok&=abs(c-l*(1+z))>7   # mask emission cores and Ca II
    ok&=abs(c-5578)>12
    y=s/np.maximum(W,1e-30);sg=1/np.sqrt(np.maximum(W,1e-30));sg=np.hypot(sg,.03*abs(y))
    x=(c-np.mean(c))/np.ptp(c)*2
    M=[]
    for i in range(n):
        q=np.interp(c,b[f'w{i}']*(1+z),gaussian_filter1d(b[f'f{i}'],4));M.append(q/np.median(q))
    out=[]
    def chi(wdm,j):
        cols=[M[j],M[j]*x]+([wdm,wdm*x] if wdm is not None else [])
        A=np.array(cols).T/sg[:,None];q,*_=np.linalg.lstsq(A[ok],(y/sg)[ok],rcond=None);r=(y/sg)-A@q
        good=(q[2]>0 if wdm is not None else True) and q[0]>0
        return (r[ok]**2).sum() if good else 1e9,q
    N=ok.sum();base=min((chi(None,j)[0],j) for j in range(n));flat=min((chi(np.ones_like(c),j)[0],j) for j in range(n))
    for (te,lg),(mw,mf) in ph.S.items():
        if te>12000:continue
        u=(mw>3500)&(mw<6000);v=mw[u];v=air2vac(v) if v[0] and AIR else v
        g0=np.arange(3600,5800,1.);t=gaussian_filter1d(np.interp(g0,v,mf[u]),1.5);t=np.interp(c,g0*(1+z),t);t/=np.median(t)
        best=min((chi(t,j)[0],j) for j in range(n));out.append((best[0],te,lg,best[1]))
    out.sort();c0=out[0][0]
    print(name,'N',N,'M only %.0f, M+featureless %.0f, M+DA %.0f'%(base[0],flat[0],c0),'best',out[:4])
    print('   by Teff (logg 8):',[(t,round(min(o[0] for o in out if o[1]==t and o[2]==8)-c0,1)) for t in sorted({o[1] for o in out})])
    return c,y,sg,out[0],M,x,ok
AIR=False
for AIR in [False,True]:
    print('model wavelengths treated as','air' if AIR else 'vacuum')
    r1=run(D['wB'],D['fB'],np.where(D['mB']==0,D['iB'],0),'DESI')
    h=fits.open('spec_lite.fits')[1].data;r2=run(10**h['loglam'],h['flux'],h['ivar'],'SDSS')

    if AIR:
        import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
        c,y,sg,best,M,x,ok=r1;print(best);np.savez('fit1.npz',c=c,y=y,sg=sg,ok=ok)
