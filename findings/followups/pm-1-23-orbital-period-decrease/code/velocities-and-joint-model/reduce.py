"""Extract and wavelength-calibrate raw FORS2 frames. Expects raw frames, arcs, flats and line catalogues in raw2/. Writes red/spec.pkl."""
import warnings; warnings.simplefilter('ignore')
import glob,numpy as np,pandas as pd,itertools; from astropy.io import fits; from scipy.ndimage import median_filter,gaussian_filter1d; from scipy.signal import find_peaks
from common import bjd,C,Time,EarthLocation,yr
c=299792.458; g=lambda h,k:h.get('ESO '+k,h.get(k)); loc=EarthLocation.from_geodetic(-70.404,-24.627,2648)
H={f:fits.getheader(f) for f in glob.glob('raw2/*FORS2*.fits') if 'MASTER' not in f and 'BIAS' not in f}
chip1=lambda f:g(H[f],'EXTNAME')=='CHIP1'
def rd(f):
    d=fits.getdata(f).astype(float); 
    for a,b,o in((0,1024,slice(0,5)),(1024,2048,slice(0,5))): d[:,a:b]-=np.median(np.r_[d[o,a:b],d[-4:,a:b]])
    return d
def cat(gr): 
    for f in glob.glob('raw2/MASTER*.fits'):
        if g(fits.getheader(f),'INS GRIS1 NAME')==gr: return np.sort(fits.getdata(f,1)['WLEN'].astype(float))
DSP={'GRIS_1400V':(5203,.635),'GRIS_1200B':(4360,.715),'GRIS_1200g':(4860,.60)}
def solve(arc,gr):
    y=arc-median_filter(arc,101); pk,pr=find_peaks(y,height=max(60,8*1.48*np.median(abs(y))),distance=5)
    p=[]
    for k in pk:
        if 4<k<2043: s=slice(k-4,k+5); w=y[s].clip(0); p.append((np.sum(np.arange(k-4,k+5)*w)/w.sum(),y[k]))
    p=np.array(p); L=cat(gr); w0,d0=DSP[gr]; best=(0,)
    x=(p[:,0]-1024)/1024
    for d in np.arange(d0*.93,d0*1.07,d0*.0025):
        for q in np.arange(-12,13,3.):
            base=d*1024*x+q*x*x
            for w in np.arange(w0-60,w0+60,.8):
                r=np.abs(L[:,None]-(base+w)[None]).min(1); n=(r<1.6).sum()-r[r<1.6].sum()*.1
                if n>best[0]: best=(n,d,q,w)
    _,d,q,w=best; co=np.array([0,q,d*1024,w])
    for tol in(1.6,1.,.6,.35,.25):
        lam=np.polyval(co,x); i=np.abs(L[:,None]-lam[None]).argmin(1); k=np.abs(L-lam[i])<tol; k&=np.abs(L-np.median(L))<1e9
        co=np.polyfit(x[i[k]],L[k],3 if k.sum()>6 else 2)
        if len(co)==3: co=np.r_[0,co]
    r=L[k]-np.polyval(co,x[i[k]]); return co,k.sum(),len(L),np.std(r)*np.sqrt(k.sum()/max(1,k.sum()-4))
S=[]; sci=[f for f in H if '__' not in f and chip1(f) and g(H[f],'INS GRIS1 NAME') in DSP and H[f]['DATE-OBS'][:4] in('2014','2016','2022','2015','2023')]
X=np.arange(2048); sol={}
for f in sorted(sci):
    h=H[f]; gr=g(h,'INS GRIS1 NAME'); ch=g(h,'DET CHIP1 ID'); key=lambda F:[q for q in H if F in q and g(H[q],'INS GRIS1 NAME')==gr and g(H[q],'DET CHIP1 ID')==ch]
    d=rd(f); mj=h['MJD-OBS']; prof=np.median(d[:,300:1800],1); prof-=np.median(prof); r0=int(prof[30:950].argmax()+30)
    tr=[]; 
    for a in range(0,2048,128): z=np.median(d[r0-12:r0+13,a:a+128],1); z=(z-np.percentile(z,20)).clip(0); tr.append((a+64,(z*np.arange(r0-12,r0+13)).sum()/z.sum()))
    tr=np.polyfit(*np.array(tr).T,2); yc=np.polyval(tr,X); R=np.arange(d.shape[0])[:,None]-yc[None]
    ob=np.abs(R)<=6; sk=(np.abs(R)>13)&(np.abs(R)<32); sky=np.nanmedian(np.where(sk,d,np.nan)[max(0,r0-45):r0+46],0); fl=np.where(ob,d-sky,0).sum(0); 
    A=[a for a in key('LAMP') if abs(H[a]['MJD-OBS']-mj)<1.6]; 
    if not A: print(f[11:-5],gr,ch,'no arc: skipped'); continue
    a=min(A,key=lambda q:abs(H[q]['MJD-OBS']-mj)); ar=rd(a); k2=(a,round(r0/12))
    F=sorted([q for q in key('SCREEN') if abs(H[q]['MJD-OBS']-mj)<1.6])[:5]; ff=np.median([np.where(np.abs(R)<=6,rd(q),0).sum(0) for q in F],0); ff/=median_filter(ff,61)
    if k2 not in sol: sol[k2]=solve(np.where(np.abs(R)<=4,ar,0).sum(0)/9,gr)
    co,n,N,rms=sol[k2]; lam=np.polyval(co,(X-1024)/1024)
    zp=np.nan
    if gr=='GRIS_1400V':
        s=np.where(sk,d,np.nan); s=np.nanmean(s[max(0,r0-45):r0+46],0); k=abs(lam-5577.34)<6; z=s[k]-np.percentile(s[k],25); j=z.argmax(); m=slice(max(0,j-4),j+5); zp=(lam[k][m]*z[m].clip(0)).sum()/z[m].clip(0).sum()-5577.34
    t=mj+2400000.5+h['EXPTIME']/172800; v=C.radial_velocity_correction(obstime=Time(t,format='jd'),location=loc).to('km/s').value
    S.append(dict(f=f[11:-5],gr=gr,t=float(bjd(t)),vh=v,zp=0 if np.isnan(zp) else zp/5577.34*c,w=lam*(1+v/c)*(1-(0 if np.isnan(zp) else zp/5577.34)),y=fl/ff,exp=h['EXPTIME'])); print(f[11:-5],gr,'row',r0,'arc %d/%d rms %.3f A'%(n,N,rms),'range %d-%d'%(lam[0],lam[-1]),'5577 shift %.1f km/s'%(zp/5577.34*c),'helio %.1f'%v,'counts %d'%np.median(fl),flush=True)
import pickle; pickle.dump(S,open('red/spec.pkl','wb'))
