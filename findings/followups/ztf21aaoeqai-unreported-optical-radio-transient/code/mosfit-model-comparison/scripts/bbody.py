"""Blackbody fits to binned ZTF+ATLAS+DECam fluxes, without a light-curve model. Bandpasses by effective wavelength."""
import csv,json,numpy as np
from astropy.cosmology import Planck15 as P
from scipy.optimize import least_squares
W=dict(zg=4783,zr=6417,ac=5350,ao=6790,du=3830,di=7820); K=dict(zg=3.74,zr=2.62,ac=3.27,ao=2.47,du=4.72,di=1.97); EBV=.0622
D=[(float(r['mjd']),r['band'],float(r['flux']),float(r['err'])) for r in csv.DictReader(open('data/phot.csv'))]
c=2.998e10;h=6.626e-27;k=1.381e-16;T0=59271.
def bb(lT,lth,l,z):
    nu=c/(l*1e-8)*(1+z); return np.pi*2*h*nu**3/c**2/np.expm1(h*nu/k/10**lT)/(1+z)**3*10**(2*lth)*1e29
out={}
rng=np.random.default_rng(0)
for a,b in((59287,59293.1),(59293.4,59297.4),(59302,59308),(59309,59313),(59314,59326)):
    S=[d for d in D if a<d[0]<b]; t=np.average([d[0] for d in S],weights=[(d[2]/d[3])**2 for d in S])
    # correct to the mid-time with a locally linear trend is not attempted: bins are short, 5% floor added
    l=np.array([W[d[1]] for d in S]);x=np.array([10**(.4*K[d[1]]*EBV) for d in S]);f=np.array([d[2] for d in S])*x;e=np.hypot(np.array([d[3] for d in S])*x,.05*f)
    res={}
    for z in(.05,.1,.15,.2,.3,.5):
        fit=lambda y:least_squares(lambda p:(bb(p[0],p[1],l,z)-y)/e,[3.85,-10.5],x_scale=[.1,.1],bounds=([3.3,-13],[4.7,-8])).x
        p=fit(f); B=np.array([fit(f+e*rng.standard_normal(len(f))) for _ in range(150)])
        DL=P.luminosity_distance(z).value*3.0857e24
        R=lambda q:10**q[...,1]*DL; L=lambda q:4*np.pi*R(q)**2*5.67e-5*10**(4*q[...,0]); v=lambda q:R(q)/((t-T0)/(1+z)*86400)/1e5
        res[z]={n:[float(g(p)),*map(float,np.percentile(g(B),[16,84]))] for n,g in(('T',lambda q:10**q[...,0]),('R',R),('L',L),('v',v))}
        if z==.05: chi=float(np.sum(((bb(*p,l,z)-f)/e)**2))
    out[f'{t:.1f}']=dict(n=len(S),bands=sorted(set(d[1] for d in S)),chi2_z0p05=chi,z=res)
    print(f'{t:.1f} n={len(S)} chi2={chi:.1f}',{z:' '.join(f'{n}={r[n][0]:.3g}[{r[n][1]:.3g},{r[n][2]:.3g}]' for n in r) for z,r in res.items() if z in(.05,.1,.15,.2,.3)})
json.dump(out,open('out/bbody.json','w'),indent=1)
