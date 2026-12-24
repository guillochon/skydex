"""Fit Montreal pure-H and pure-He atmospheres to UV-IR photometry with the DR4 orbital parallax fixed; get host mass, age, companion mass."""
import numpy as np,sys,json
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.optimize import brentq
D='mod/';COL='Teff logg M Mbol BC U B V R I J2 H2 K2 YM JM HM KM W1 W2 W3 W4 S1 S2 S3 S4 u g r i z pg pr pi pz py G2 BP2 RP2 G BP RP FUV NUV su sv sg sr si sz Age'.split()
def table(f):
    d=np.array([[float(x) for x in l.split()] for l in open(D+f).read().split('\n')[2:] if len(l.split())==len(COL)])
    T=np.unique(d[:,0]);g=np.unique(d[:,1]);c=d[np.lexsort((d[:,1],d[:,0]))].reshape(len(T),len(g),-1);c=c.copy();c[...,-1]=np.log10(c[...,-1]);return T,g,c
class Atm:
    def __init__(s,f):
        s.T,s.g,s.c=table(f);s.f=RGI((np.log10(s.T),s.g),s.c)
    def __call__(s,T,g):return dict(zip(COL,s.f((np.log10(T),g))))
    def arr(s,T,g,cols):return s.f((np.log10(T),g))[...,[COL.index(c) for c in cols]]
ATM={'H':Atm('Table_DA'),'He':Atm('Table_DB')}
AX=dict(NUV=2.9,U=1.55,u=1.55,B=1.32,V=1.0,g=1.2,r=.84,i=.63,z=.46,pg=1.16,pr=.84,pi=.65,pz=.51,py=.42,sv=1.45,G=.80,BP=1.0,RP=.62,JM=.28,HM=.18,KM=.12,W1=.06)  # A_band/A_V approx
# magnitudes: value, error (native system: PS1/SDSS/GALEX/SkyMapper AB, others Vega)
OBS={'A':dict(pg=(18.526,.006),pr=(18.388,.006),pi=(18.396,.005),pz=(18.447,.009),py=(18.526,.0125),G=(18.3655,.003),BP=(18.5838,.017),RP=(18.0800,.017),U=(18.335,.066),sv=(18.735,.10),JM=(17.87,.05),KM=(17.66,.12),W1=(17.302,.06),NUV=(20.77,.35)),
     'B':dict(pg=(16.1046,.0034),pr=(16.3615,.003),pi=(16.6241,.0033),pz=(16.8605,.0045),py=(17.0107,.006),G=(16.2198,.003),BP=(16.1961,.004),RP=(16.3221,.005),u=(16.390,.014),JM=(16.67,.05),HM=(16.62,.06),KM=(16.77,.11),NUV=(16.18,.02))}
PLX={'A':(11.935+.054,.085),'B':(11.387+.066,.045)}
FLOOR=dict(NUV=.10,G=.01,BP=.015,RP=.015,U=.05,u=.04,sv=.05,W1=.05)
# mass functions (Msun) from refit_orbit.py; A = WDJ0600-2930, B = WDJ0209+3804
F={'A':(.629,.016),'B':(.549,.0135)}
def m2(f,m1):
    return brentq(lambda x:x**3/(x+m1)**2-f,.05,9)
def setup(n,bands,AV):
    b=[k for k in OBS[n] if k in bands];m=np.array([OBS[n][k][0]-AV*AX[k] for k in b]);e=np.array([np.hypot(OBS[n][k][1],FLOOR.get(k,.03 if k[0] in'JHK' else .02)) for k in b]);return b,m,e
LT=np.linspace(np.log10(5000),np.log10(20000),901);LG=np.linspace(7.3,8.9,401);GT,GG=np.meshgrid(LT,LG,indexing='ij')
_c={}
def fit(n,atm,bands,AV=0,sp=None,plx=None):
    b,m,e=setup(n,bands,AV);pl,pe=plx or PLX[n]
    if (atm,tuple(b)) not in _c:_c[atm,tuple(b)]=ATM[atm].arr(10**GT,GG,b)
    M=_c[atm,tuple(b)];mu=5*np.log10(100/pl);emu=5/np.log(10)*pe/pl
    C=np.diag(e**2)+emu**2;I=np.linalg.inv(C);r=m-mu-M;x=np.einsum('...i,ij,...j',r,I,r)
    if sp:x=x+((10**GT-sp[0])/sp[1])**2+((GG-sp[2])/sp[3])**2
    p=np.exp(-.5*(x-x.min()));p/=p.sum();q=ATM[atm].arr(10**GT,GG,['M','Age']) if (atm,'q') not in _c else _c[atm,'q'];_c[atm,'q']=q
    i=np.unravel_index(x.argmin(),x.shape);av=lambda z:(float((p*z).sum()),float(np.sqrt((p*z*z).sum()-(p*z).sum()**2)))
    s=dict(T=av(10**GT),g=av(GG),M=av(q[...,0]),age=av(10**q[...,1]/1e9),chi2=float(x.min()),n=len(b),Tb=float(10**LT[i[0]]),gb=float(LG[i[1]]),res={k:round(float(v),3) for k,v in zip(b,(r-0)[i])});return s
ALL=set(AX)-{'W1'}   # W1 blends with neighbours 5-9 arcsec away
SETS={'all':ALL,'no UV':ALL-{'NUV','U','u','sv'},'optical PS1+Gaia':{'pg','pr','pi','pz','py','G','BP','RP'},'PS1':{'pg','pr','pi','pz','py'},'Gaia':{'G','BP','RP'}}
if __name__=='__main__':
    out={}
    for n in 'AB':
        for atm in('H','He'):
            for s,bb in SETS.items():
                for AV in((0,.03) if s=='all' else (0,)):
                    r=fit(n,atm,bb,AV);M,eM=r['M'];mm=m2(F[n][0],M);es=np.hypot((m2(F[n][0]+F[n][1],M)-mm),(m2(F[n][0],M+eM)-mm));r['M2']=(mm,es);out[f'{n}|{atm}|{s}|{AV}']=r
                    print(n,atm,s,'AV',AV,'T %.0f(%.0f) logg %.3f(%.3f) M %.3f(%.3f) age %.2f(%.2f) chi2 %.1f/%d M2 %.3f(%.3f)'%(*r['T'],*r['g'],M,eM,*r['age'],r['chi2'],r['n']-2,mm,es))
                    if s=='all' and AV==0:print('    resid',r['res'])
    json.dump(out,open('host_fits.json','w'),indent=1)
