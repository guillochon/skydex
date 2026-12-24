"""Rebuild the main numbers from the tables in this folder. Needs numpy, scipy and pandas."""
import os,numpy as np,pandas as pd
from scipy.stats import poisson
os.chdir(os.path.dirname(os.path.abspath(__file__)))
P0,T0=0.242309971,57500.186179                     # the finding's ephemeris
d=pd.read_csv('phases.csv');N=(d.mean_bmjd_tdb-T0)/P0;y,e=d.phase_of_max_vs_finding_ephemeris,d.err
q,c=np.polyfit(N,y,1,w=1/e,cov='unscaled');P=P0*(1+q[0]);n=round(-c[0,1]/c[0,0]);T=T0+(n+q[1]+q[0]*n)*P0
print('P = %.9f +- %.9f d, brightest at BMJD_TDB %.5f +- %.5f, chi2 %.1f for %d dof'%(P,np.sqrt(c[0,0])*P0,T,np.sqrt(c[1,1]+2*n*c[0,1]+n*n*c[0,0])*P0,(((y-np.polyval(q,N))/e)**2).sum(),len(d)-2))
print('finding period, free phase: chi2 %.1f'%(((y-np.average(y,weights=e**-2))/e)**2).sum())
print('pulsar ascending node (circular orbit): %.5f'%(T+P/4))
x=pd.read_csv('swift_xrt_photons.csv');r=np.hypot(x.east_arcsec,x.north_arcsec);b=((r>60)&(r<200)).sum()*10**2/(200**2-60**2);k=(r<10).sum()
print('X-ray photons within 10 arcsec: %d, expected %.2f, chance %.1e'%(k,b,poisson.sf(k-1,b)))
l=pd.read_csv('lookalikes.csv');area=20*np.pi*.8**2;s=l[(l.ls_power>.9)&(l.rms_after_fold<.1)];u=3.0/area
print('look-alikes: %d stars in %.1f sq deg, smoothly periodic: %d (the target). 95%% limit %.3f per sq deg'%(len(l),area,len(s),u))
print('expected by chance: <%.1e within 1.36 arcmin, <%.1e in the 95%% gamma-ray ellipse'%(u*np.pi*(1.36/60)**2,u*np.pi*2.77*2.61/3600))
rng=np.random.default_rng(0);z=rng.normal(size=(2000000,2));dec=44.2795+z[:,0]*2.77/60/2.4477;ra=183.4944+z[:,1]*2.61/60/2.4477/np.cos(np.radians(44.28))
print('random points in the gamma-ray error region that would be named J1213-4415: %.2f'%((ra>=183.25)&(ra<183.5)&(dec>=44.25)&(dec<44+16/60)).mean())
