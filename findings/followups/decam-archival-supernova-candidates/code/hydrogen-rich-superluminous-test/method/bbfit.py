"""Black-body luminosity, temperature and radius against time from photometry in flux space (nMgy, observed), at fixed z."""
import numpy as np,csv,sys
from scipy.optimize import least_squares
from astropy.cosmology import Planck18 as cos
h,c,k,sb=6.62607e-27,2.99792e10,1.380649e-16,5.67037e-5
EBV=.0294*.86
BAND={'dg':(4730,1300,3.68),'dr':(6420,1450,2.47),'di':(7840,1470,1.83),'dz':(9260,1500,1.40),'dY':(10090,1000,1.20),'pr':(6170,1390,2.60),'pi':(7520,1290,1.94),'vr':(6300,1300,2.55),'GG':(6400,4000,2.5)}  # effective wavelength, width, A/E(B-V) (SF11 scale x 1/0.86 handled in EBV)
for b in BAND: l,w,a=BAND[b]; BAND[b]=(l,w,a/.86)
def bb(b,T,R,z):
    l0,w,_=BAND[b]; l=np.linspace(l0-w/2,l0+w/2,9)*1e-8; nu=c/l*(1+z); D=cos.luminosity_distance(z).to('cm').value
    f=np.pi*2*h*nu**3/c**2/np.expm1(h*nu/k/T)*(R/D)**2*(1+z); return f.mean()/3.631e-29   # nMgy
def ext(b): return 10**(-.4*BAND[b][2]*EBV)
def fit(pts,z,sys_=.03,n=300,rng=np.random.default_rng(1)):
    b=[p[0] for p in pts]; f=np.array([p[1] for p in pts]); e=np.hypot([p[2] for p in pts],sys_*f); ee=np.array([ext(x) for x in b])
    def go(y): r=least_squares(lambda q:(np.array([bb(x,np.exp(q[0]),np.exp(q[1]),z) for x in b])*ee-y)/e,[np.log(1e4),np.log(3e15)],bounds=([np.log(2500),np.log(1e14)],[np.log(9e4),np.log(5e17)])); return r
    r=go(f); S=np.array([go(f+e*rng.standard_normal(len(f))).x for _ in range(n)]); T,R=np.exp(r.x); Ts,Rs=np.exp(S).T; L=lambda T,R:4*np.pi*R**2*sb*T**4
    q=lambda x:np.percentile(x,[16,84]); return dict(T=T,Tr=q(Ts),R=R,Rr=q(Rs),L=L(T,R),Lr=q(L(Ts,Rs)),chi2=2*r.cost,n=len(f))
if __name__=='__main__':
    P=[(float(r['mjd']),r['band'],float(r['flux'])/3.631,float(r['err'])/3.631) for r in csv.DictReader(open(sys.argv[1]))]
    for a,b in ((56924,56925),(56930,56931),(56990,56993),(57000,57009)):
        for z in (.373,):
            r=fit([(p[1],p[2],p[3]) for p in P if a<p[0]<b],z); print(a,z,{k:(np.array(v)/(1e43 if k[0]=='L' else 1e15 if k[0]=='R' else 1)).round(2).tolist() for k,v in r.items()})
