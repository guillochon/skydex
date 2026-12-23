import numpy as np,warnings;warnings.simplefilter('ignore')
from astropy.coordinates import SkyCoord,Galactic,Galactocentric,CylindricalDifferential,CartesianDifferential
import astropy.units as u
from scipy.stats import multivariate_normal as mv
c=SkyCoord(291.70128*u.deg,-.5682*u.deg,pm_ra_cosdec=-4.616*u.mas/u.yr,pm_dec=-2.166*u.mas/u.yr,distance=1*u.kpc).galactic
print('l,b',c.l.deg,c.b.deg,'mu_l*',c.pm_l_cosb.value,'mu_b',c.pm_b.value)
rng=np.random.default_rng(1);obs=np.array([c.pm_l_cosb.value,c.pm_b.value]);d=np.arange(.3,14,.1);L=[]
S=SkyCoord(l=c.l,b=c.b,distance=1*u.kpc,frame='galactic')
gc=Galactocentric()
for disc,(lag,sR,sp,sz,hz,hR) in dict(thin=(10,38,28,20,.3,2.6),thick=(45,65,50,42,.9,2.0)).items():
    P=[]
    for D in d:
        g=SkyCoord(l=c.l,b=c.b,distance=D*u.kpc,frame='galactic').transform_to(gc);x,y,z=g.x.value,g.y.value,g.z.value;R=np.hypot(x,y)
        n=1500;vR=rng.normal(0,sR,n);vp=rng.normal(230-lag,sp,n);vz=rng.normal(0,sz,n);cx,sx=x/R,y/R
        vx=vR*cx+vp*sx;vy=vR*sx-vp*cx
        q=SkyCoord(x=np.full(n,x)*u.kpc,y=np.full(n,y)*u.kpc,z=np.full(n,z)*u.kpc,v_x=vx*u.km/u.s,v_y=vy*u.km/u.s,v_z=vz*u.km/u.s,frame=gc).transform_to(Galactic())
        a=np.c_[q.pm_l_cosb.value,q.pm_b.value];C=np.cov(a.T)+np.eye(2)*.55**2;P.append((mv(a.mean(0),C).pdf(obs),*a.mean(0),D*D*np.exp(-abs(z)/hz-(R-8.1)/hR)))
    P=np.array(P);plx=np.exp(-.5*((.538-1/d)/.397)**2)
    for nm,w in (('PM only x volume prior',P[:,0]*P[:,3]),('PM x parallax x prior',P[:,0]*P[:,3]*plx),('parallax x prior',P[:,3]*plx),('PM likelihood only',P[:,0]),('PM x parallax no density prior',P[:,0]*plx)):
        cdf=np.cumsum(w)/w.sum();print(disc,nm,'5/16/50/84/95%',[round(float(d[np.searchsorted(cdf,x)]),1) for x in (.05,.16,.5,.84,.95)])
    print('  expected PM at 1,2,4,7 kpc',[np.round(P[np.abs(d-x).argmin(),1:3],1).tolist() for x in (1,2,4,7)])
