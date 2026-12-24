"""Measure line velocities. Needs red/spec.pkl (reduce.py) and the ESO reduced spectra ADP*.fits in spec/."""
import warnings; warnings.simplefilter("ignore")
import pickle,glob,numpy as np; from common import *; from astropy.io import fits; from scipy.ndimage import median_filter,gaussian_filter1d
c=299792.458
S=[dict(s,src='raw') for s in pickle.load(open('red/spec.pkl','rb')) if s['gr']=='GRIS_1400V']
for f in glob.glob('spec/ADP*.fits'):
    h=fits.open(f); hd=h[0].header
    if hd.get('ESO INS GRIS1 NAME') not in('GRIS_1400V','GRIS_1200B'): continue
    d=h[1].data; w=np.ravel(d['WAVE']); w=w*(10 if w.max()<2000 else 1); y=np.ravel(d['FLUX_REDUCED']); k=y>0; t=hd['MJD-OBS']+2400000.5+hd['EXPTIME']/172800
    v=C.radial_velocity_correction(obstime=Time(t,format='jd'),location=EarthLocation.from_geodetic(-70.404,-24.627,2648)).to('km/s').value
    S.append(dict(f=hd['DATE-OBS'][:19],gr=hd['ESO INS GRIS1 NAME'],t=float(bjd(t)),vh=v,zp=0,w=w[k]*(1+v/c),y=y[k],exp=hd['EXPTIME'],src='adp'))
for s in S: s['ph']=float(ph(s['t']))
S.sort(key=lambda s:s['ph'])
from scipy.optimize import curve_fit,least_squares
A=[s for s in S if s['gr']=='GRIS_1400V' and s['exp']>100]; rng=np.random.default_rng(1)
G=lambda v,v0,s:np.exp(-.5*((v-v0)/s)**2)
def seg(s,l0,R): v=c*(s['w']/l0-1); k=abs(v)<R; y=s['y'][k]; return v[k],y/np.median(y)
def absl(s,l0,R=450,s0=90,deg=2,g0=0):
    v,y=seg(s,l0,R); f=lambda v,d,v0,sg,*p:np.polyval(p,v/R)-d*G(v,v0,sg)
    best=None
    for g in(-150,-60,30,120):
        try:
            p,cv=curve_fit(f,v,y,p0=[.05,g,s0]+[0]*deg+[1],bounds=([0,-350,35]+[-9]*(deg+1),[1,350,190]+[9]*(deg+1))); r=np.std(y-f(v,*p))
            if best is None or r<best[0]: best=(r,p,cv)
        except Exception: pass
    if best is None: return np.nan,np.nan,0
    r,p,cv=best; return p[1],np.sqrt(cv[1,1]),p[0]/r
def em(s,l0=5411.52,R=2300):
    """broad emission + narrow absorption on a linear continuum"""
    v,y=seg(s,l0,R); f=lambda v,A1,m,sg,d,v0,w,a,b:a+b*v/R+A1*G(v,m,sg)-d*G(v,v0,w)
    best=None
    for m in(-400,0,400):
        for g in(-100,50,150):
            try:
                p,cv=curve_fit(f,v,y,p0=[.15,m,450,.1,g,100,1,0],bounds=([0,-900,150,0,-400,40,0,-2],[9,900,1200,1,400,250,3,2])); r=np.std(y-f(v,*p))
                if best is None or r<best[0]: best=(r,p,cv)
            except Exception: pass
    r,p,cv=best; return p[1],np.sqrt(cv[1,1]),p[4],np.sqrt(cv[4,4]),p[2]
def wing(s,l0,lo,hi,R=3200,side=None):
    """flux centroid of the line, whole profile above continuum between fixed velocities, and level bisector at 25-45% height"""
    v,y=seg(s,l0,R); k=(v<lo)|(v>hi); p=np.polyfit(v[k],y[k],1); z=y-np.polyval(p,v); z=gaussian_filter1d(z,1); m=(v>lo)&(v<hi); pk=z[m].max(); o=[]
    for q in(.2,.25,.3,.35):
        i=np.where(m&(z>q*pk))[0]; a,b=i[0],i[-1]; L=v[a-1]+(q*pk-z[a-1])/(z[a]-z[a-1])*(v[a]-v[a-1]); U=v[b]+(z[b]-q*pk)/(z[b]-z[b+1])*(v[b+1]-v[b]); o.append((L+U)/2)
    return np.mean(o),np.std(o)
T={}
def orb(n,ph,v,e,jit=8):
    ph,v,e=map(np.array,(ph,v,e)); k=np.isfinite(v)&np.isfinite(e); ph,v,e=ph[k],v[k],e[k]
    for _ in range(30):
        w=1/np.hypot(e,jit); M=np.c_[np.ones_like(ph),np.sin(2*np.pi*ph),np.cos(2*np.pi*ph)]; cv=np.linalg.inv((M*w[:,None]**2).T@M); b=cv@(M.T@(w*w*v)); r=v-M@b; x=(r*w)@(r*w)/(len(v)-3); jit=max(1,jit*x**.5)
    K=np.hypot(b[1],b[2]); eK=np.sqrt((b[1:]@cv[1:,1:]@b[1:]))/K; p0=np.arctan2(-b[2],b[1])/(2*np.pi)  # v=g+K sin2pi(ph-p0)
    ep=np.sqrt(np.array([b[2],-b[1]])@cv[1:,1:]@np.array([b[2],-b[1]]))/K**2/(2*np.pi); fl='red-crossing phase'
    print(f'{n:26s} N={len(v)} gamma {b[0]:7.1f}+-{cv[0,0]**.5:.1f} K {K:6.1f}+-{eK:.1f} {fl} {p0%1:.3f}+-{ep:.3f} rms {np.std(r):.1f}'); return b,cv,p0%1,K,eK
P=[s['ph'] for s in A]; out={}
for n,l,kw in(('OIII 5592 abs',5592.252,dict(R=600)),('HeII 4542 abs',4541.59,dict(R=380)),('CIII/OIII? 5696',0,0),('DIB 5780 control',5780.48,dict(R=600)),('HeI 5048 abs',5047.74,dict(R=500))):
    if not l: continue
    X_=[absl(s,l,**kw) if s['w'][0]<l-8 else (np.nan,np.nan,0) for s in A]; print(n,[(round(p,2),round(x[0]) if np.isfinite(x[0]) else None,round(x[1],1) if np.isfinite(x[1]) else None) for p,x in zip(P,X_)]); out[n]=X_; orb(n,P,[x[0] for x in X_],[x[1] for x in X_])
E5=[em(s) for s in A]; print('5412',[(round(p,2),round(x[0]),round(x[2]),round(x[4])) for p,x in zip(P,E5)]); out['5412em']=E5
orb('HeII 5412 broad em',P,[x[0] for x in E5],[max(5,x[1]) for x in E5],30); orb('HeII 5412 abs',P,[x[2] for x in E5],[max(3,x[3]) for x in E5])
for n,l,lo,hi in(('HeII 5412 bisector',5411.52,-1500,1700),('HeII 4686 bisector',4685.7,-1150,1600)):
    X_=[wing(s,l,lo,hi) for s in A]; print(n,[(round(p,2),round(x[0])) for p,x in zip(P,X_)]); out[n]=X_; orb(n,P,[x[0] for x in X_],[max(10,x[1]) for x in X_],30)
import pickle; pickle.dump((P,[s['f'] for s in A],[s['t'] for s in A],out),open('red/rv.pkl','wb'))
