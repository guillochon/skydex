"""Loaders, clocks and the plate period search for PM 1-23. Run every script from the folder that holds raw/."""
import warnings; warnings.filterwarnings("ignore")
import sys, glob, pickle
import json,io,numpy as np,pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
import astropy.units as u
from astropy.utils import iers; iers.conf.auto_download=False
P0=1.2628; T0=2459000.0   # fixed reference clock (orbital)
C=SkyCoord(103.555981,-10.760630,unit='deg')
def bjd(jd,scale='utc'):
    t=Time(jd,format='jd',scale=scale,location=EarthLocation.from_geodetic(0,0)); return (t.tdb+t.light_travel_time(C)).jd
def yr(t): return 2000+(np.asarray(t)-2451544.5)/365.25
def clip(d,n=5):
    m=np.median(d.m); s=1.4826*np.median(abs(d.m-m)); return d[abs(d.m-m)<n*s].copy()
def asas(ap=2):
    # ap 2 as in the parent/first follow-up: column 1+ap
    v=[[float(x) for x in r[:11]] for l in open('raw/pm.asas') if l.strip() and l[0]!='#' and (r:=l.split())[11] in 'AB']
    v=np.array(v); d=pd.DataFrame(dict(t=v[:,0]+2450000+65/86400,m=v[:,1+ap],e=np.maximum(v[:,6+ap],.02),g='a'))
    return clip(d[d.m<29])
def asassn(b):
    a=pd.read_csv('raw/pm_aperture.csv',comment='#'); a=a[(a.quality==0)&(a.flux_err>0)&(a.band==b)&(a.flux>0)]
    out=[]
    for k,x in a.groupby(['field','camera']):
        if len(x)<20: continue
        md=np.median(x.flux); d=pd.DataFrame(dict(t=x.bjd,m=-2.5*np.log10(x.flux/md),e=1.0857*x.flux_err/x.flux,g='_'.join(map(str,k)))); out.append(clip(d))
    return pd.concat(out)
def ps1():
    p=pd.read_csv('raw/ps1_det.csv'); p=p[(p.psfFlux>0)&(p.psfQfPerfect>.95)]
    d=pd.DataFrame(dict(t=bjd(p.obsTime.values+2400000.5),m=-2.5*np.log10(p.psfFlux)+8.9,e=.02,g=p.filterID.map(dict(zip(range(1,6),'grizy'))),info=p.infoFlag)); return d
# DASCH DR7 times these two plates with the longitude of Bloemfontein, but the logbook places the telescope at Arequipa.
# {plate: DASCH mid-exposure JD}. Add 390.7 min (the difference in longitude), only while the archive still serves the old time.
MF1926={10116:2424622.223045,10124:2424623.220234}; SHIFT=390.7/1440
def fix1926(d):
    old=d.plate_number.map(MF1926); k=(d.series=='mf')&((d.date_jd-old).abs()<.01); d=d.copy(); d.loc[k,'date_jd']+=SHIFT
    return d
def dasch(fn='raw/dasch_apass_406541342104538.json'):
    d=pd.read_csv(io.StringIO('\n'.join(json.load(open(fn))))); d=fix1926(d[(d.magcal_magdep<30)])
    d=d.assign(t=bjd(d.date_jd.values),m=d.magcal_magdep,e=d.magcal_local_rms,g=d.series); return d
def X(t,P,nh,base=1):
    a=2*np.pi*(np.asarray(t)-T0)/P; k=np.arange(1,nh+1); return np.c_[np.cos(a[:,None]*k),np.sin(a[:,None]*k)]

# ---- Harvard plates: free period and curvature, one zero point per plate series ----
tm=2429000.
def load(fn,lo=1920,hi=1956,ser=None):
    d=dasch(fn); d['y']=yr(d.t); d=d[(d.y>lo)&(d.y<hi)&(d.time_accuracy_days<.05)&(d.e<.5)]
    d=d[abs(d.m-d.m.median())<1.1]
    if ser: d=d[d.g.isin(ser)]
    n=d.g.value_counts(); return d[d.g.isin(n[n>=8].index)].copy()
class S:
    def __init__(s,d):
        s.d=d; s.t=d.t.to_numpy(); s.w=1/np.hypot(d.e.to_numpy(),.12); D=pd.get_dummies(d.g).to_numpy(float); s.Q=np.linalg.qr(D*s.w[:,None])[0]; s.m=d.m.to_numpy(); s.u=(s.t-tm)/365.25
    def setup(s,P2,qs):
        s.P2=P2;s.qs=qs;s.b=[]
        for q in qs:
            ph=2*np.pi*((s.t-tm)-q*s.u**2/1440)[None,:]/P2[:,None]; c=np.cos(ph)*s.w; z=np.sin(ph)*s.w; c-=(c@s.Q)@s.Q.T; z-=(z@s.Q)@s.Q.T
            s.b.append((c,z,(c*c).sum(1),(z*z).sum(1),(c*z).sum(1)))
    def pw(s,m):
        y=m*s.w; y=y-s.Q@(s.Q.T@y); o=[]
        for c,z,cc,ss,cs in s.b: a=c@y; b=z@y; o.append((a*a*ss-2*a*b*cs+b*b*cc)/(cc*ss-cs**2))
        return np.array(o)/((y@y)/len(y))
PF='raw/dasch_apass_406541342104538.json'
P2=0.6314*(1+np.arange(-.0025,.0035,1.4e-5)); qs=np.arange(-6,4.1,.5)
