"""Light-curve tables: flux (nJy, unlensed, z=1.895) for each class, on rest phase x A_V grid."""
import numpy as np,sncosmo as sn,extinction,warnings
from astropy.cosmology import FlatLambdaCDM
warnings.filterwarnings('ignore')
Z=1.895;DM=FlatLambdaCDM(70,.3).distmod(Z).value
BANDS=['f105w','f125w','f140w','f160w','f150w','f200w','f210m','f277w','f300m','f356w','f444w']
AV=np.arange(0,3.01,.1);PH=np.arange(-90,260.1,1.)
EBV_MW=.0349
def filt(b):
    f=sn.get_bandpass(b);w=np.linspace(f.minwave(),f.maxwave(),120);t=f(w)/w;t/=t.sum()
    return w,t*10**(-.4*extinction.ccm89(w,3.1*EBV_MW,3.1))
FL={b:filt(b) for b in BANDS}
DU={b:10**(-.4*AV[:,None]*extinction.ccm89(FL[b][0]/(1+Z),1.,3.1)) for b in BANDS}
def table(fnu):  # fnu(phases,rest wavelengths)-> observed-frame nJy before dust
    return np.stack([(fnu(PH,FL[b][0]/(1+Z))*FL[b][1])@DU[b].T for b in BANDS],-1).astype('f4')  # ph,av,band
def sntable(k,shape=1.):
    s=sn.get_source(k)
    if k=='salt3-nir':s.set(x1=shape,c=0.);st=1.
    else:st=shape if k=='hsiao' else 1.
    pk=s.peakphase('bessellb',sampling=.25);m0=s.peakmag('bessellb','ab',sampling=.25)
    lo=(s.minphase()-pk)*st;hi=(s.maxphase()-pk)*st
    hi=min(hi,150)
    norm=10**(-.4*(DM-m0))/(1+Z)     # rest-B peak = 0 mag absolute
    def fnu(ph,w):
        p=np.clip(ph,lo,hi);f=np.maximum(s.flux(p/st+pk,w),0)*w[None]**2*(1+Z)**2/2.99792458e18*1e32*norm
        f[ph<lo]=0
        # beyond coverage: log-linear decline using the last 20 rest days, at least 0.01 mag/day
        e=np.maximum(s.flux(np.array([hi-20,hi])/st+pk,w),1e-60);r=np.maximum(-2.5*np.log10(e[1]/e[0])/20,.01)
        o=ph>hi;f[o]*=10**(-.4*r[None]*(ph[o]-hi)[:,None])
        return f
    return table(fnu),(lo,hi)
def bb(R,T):  # R cm(ph), T K(ph) -> fnu
    dl=10**(DM/5+1)*3.0857e18
    def f(ph,w):
        nu=2.99792458e18/w
        x=np.clip(6.62607e-27*nu[None]/(1.380649e-16*T(ph)[:,None]),0,300)
        B=2*6.62607e-27*nu**3/2.99792458e10**2/np.expm1(x)
        return np.pi*B*(R(ph)[:,None]/dl)**2*(1+Z)*1e32
    return f
def bbtable(L,T):
    return table(bb(lambda p:np.sqrt(np.maximum(L(p),1e-9)/(4*np.pi*5.6704e-5*T(p)**4)),T))
