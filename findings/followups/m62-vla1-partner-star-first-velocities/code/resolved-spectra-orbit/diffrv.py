"""Velocity differences by regression on a synthetic (noise-free) line-gradient template, so detector pattern cannot act as a template."""
import numpy as np,pickle
from rv2 import D,V,TR,X,cont
from rv3 import ext3
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
C=299792.458
WP=fits.open('phx/WAVE.fits')[0].data.astype(float); s=(WP>3700)&(WP<6000); wv=WP[s]
sig2=1e4/wv; nn=1+5.792105e-2/(238.0185-sig2**2)+1.67917e-3/(57.362-sig2**2); wa=wv/nn
G=np.arange(3750,5900,.1); TS=['04500-1.50','05000-2.50','05500-3.50','05800-3.50','06000-3.50','06200-4.00']
SY={}
for t in TS:
    f=np.interp(G,wa,gaussian_filter1d(fits.open(f'phx/{t}.fits')[0].data[s].astype(float),5)); SY[t]=f
masks=[(4322,4360),(4842,4880),(4086,4118)]
dvdt=lambda v:None
HE=np.array([fits.open(f'hst/{v}_sx1.fits')[1].header['V_HELIO'] for v in V]); SH=np.array([fits.open(f'hst/{v}_sx1.fits')[1].header['SHIFTA1'] for v in V])
T=np.array([(lambda h:(h['EXPSTART']+h['EXPEND'])/2)(fits.open(f'hst/{v}_sx1.fits')[1].header) for v in V])
def synth(t,wl,v,fw=4.6):
    k=fw/2.355/.1; f=gaussian_filter1d(SY[t],k); f=np.convolve(f,np.ones(27)/27,'same'); return np.interp(wl/(1+v/C),G,f)
def basis(x,n): z=(x-x.mean())/np.ptp(x)*2; return np.polynomial.chebyshev.chebvander(z,n)
def fitmean(wl,f,e,mask):
    best=None
    for t in TS:
        for fw in (3.8,4.6,5.6):
          for v in np.arange(-250,151,40):
            y=synth(t,wl,v,fw); A=(basis(wl,9)*y[:,None])[mask]/e[mask,None]; b=f[mask]/e[mask]; c=np.linalg.lstsq(A,b,rcond=None)[0]; x2=np.minimum((b-A@c)**2,25).sum()
            if best is None or x2<best[0]: best=(x2,t,fw,v)
    _,t,fw,v0=best; vs=v0+np.arange(-60,61,10.); X2=[]
    for v in vs:
        y=synth(t,wl,v,fw); A=(basis(wl,9)*y[:,None])[mask]/e[mask,None]; b=f[mask]/e[mask]; c=np.linalg.lstsq(A,b,rcond=None)[0]; X2.append(np.minimum((b-A@c)**2,25).sum())
    p=np.polyfit(vs,X2,2); return best[0],t,fw,-p[1]/2/p[0]
def run(a,lo=3800,hi=5640,inject=None,use=None,specs=None):
    y0,h=a
    E=specs or [ext3(v,y0,h) for v in V]; n=len(E)
    wl0=np.mean([x[0] for x in E],0)           # mean solution; spectra compared pixel by pixel
    m=(wl0>lo)&(wl0<hi)
    for q,r in masks: m&=~((wl0>q)&(wl0<r))
    if use is not None: m&=use(wl0)
    F=np.array([x[1] for x in E]);S=np.array([x[2] for x in E])
    sc=np.array([np.median(f[(wl0>4500)&(wl0<5600)]) for f in F]); F/=sc[:,None];S/=sc[:,None]
    good=(S<.5); W=np.where(good,1/np.clip(S,.004,None)**2,1e-12)
    mean=(F*W).sum(0)/W.sum(0); em=1/np.sqrt(W.sum(0)); em=np.sqrt(em**2+(.01*np.abs(mean))**2)
    x2,t,fw,v0=fitmean(wl0,mean,em,m)
    y=synth(t,wl0,v0,fw); Ac=basis(wl0,9)*y[:,None]; c=np.linalg.lstsq(Ac[m]/em[m,None],mean[m]/em[m],rcond=None)[0]; con=basis(wl0,9)@c; mod=con*y
    dm=(con*(synth(t,wl0,v0+30,fw)-synth(t,wl0,v0-30,fw)))/60  # d model / d(km/s)
    if inject is not None: F=F+dm*np.asarray(inject)[:,None]
    ref=mean if inject is None else (F*W).sum(0)/W.sum(0)
    d=[];de=[]
    for i in range(n):
        # leave-one-out reference
        Wo=np.delete(W,i,0);Fo=np.delete(F,i,0); r0=(Fo*Wo).sum(0)/Wo.sum(0); sg=np.sqrt(1/W[i]+1/Wo.sum(0))
        yv=(F[i]-r0); A=np.column_stack([dm,basis(wl0,5)*mod[:,None],np.ones(len(wl0))*np.median(mean)])
        mm=m&(sg<10); 
        for _ in range(6):
            cc=np.linalg.lstsq(A[mm]/sg[mm,None],yv[mm]/sg[mm],rcond=None)[0]; r=(yv-A@cc)/sg; s_=1.48*np.median(np.abs(r[mm])); new=m&(sg<10)&(np.abs(r)<3.5*s_)
            if (new==mm).all(): break
            mm=new
        cov=np.linalg.inv((A[mm]/sg[mm,None]).T@(A[mm]/sg[mm,None])); d.append(cc[0]*(n-1)/n); de.append(np.sqrt(cov[0,0])*max(1,np.std(r[mm])))
    d=np.array(d); d-=d.mean()           # detector-frame shift, km/s
    dl=np.array([np.median((x[0]-wl0)[m]/wl0[m])*C for x in E])   # wavelength solution (lamp+helio) per visit
    vel=d+dl; vel-=vel.mean()
    return dict(row=y0,h=h,det=d,v=vel,e=np.array(de),T=t,fw=fw,v0=v0,c2=x2/m.sum(),flux=sc,dl=dl,specs=E)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as PE
    rows=[727,891,816,536,769,944,398,961]
    with PE(3) as ex: R=list(ex.map(run,[(y,h) for h in (3.0,1.6) for y in rows],chunksize=1))
    pickle.dump((V,T,R),open('hst/diff.pkl','wb')); o=np.argsort(T)
    print('t',np.round(T[o],2)); print('lamp+helio',np.round(R[0]['dl'][o]))
    for r in R: 
        b=np.sum(r['det']*-r['dl']/r['e']**2)/np.sum(r['dl']**2/r['e']**2); eb=1/np.sqrt(np.sum(r['dl']**2/r['e']**2))
        print(r['row'],r['h'],r['T'],r['fw'],'v0 %.0f c2 %.1f'%(r['v0'],r['c2']),'det',np.round(r['det'][o]).astype(int),'e',np.round(r['e'][o]).astype(int),'chi2(0) %.0f'%np.sum((r['det']/r['e'])**2),'follow-lamp slope %.2f+-%.2f'%(b,eb))
