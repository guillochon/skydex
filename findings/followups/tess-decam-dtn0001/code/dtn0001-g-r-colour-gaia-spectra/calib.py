"""Zero points and colour terms for one or two frames from Gaia DR3 XP synthetic DECam magnitudes and, separately, DECaPS DR2."""
import numpy as np,sys,json
from astropy.table import Table
from scipy.spatial import cKDTree
C=2.99792458e17 # nm/s
def filt(b):
    a=np.loadtxt(f'decam_{b}.dat');return a[:,0]/10,a[:,1]
def synth(v,b):
    """AB mag from GAVO 400-800 nm sampled XP spectra (W/m2/nm)"""
    wl=np.arange(400,801,10.);l,t=filt(b);g=np.arange(400,800.5,1.);T=np.interp(g,l,t,left=0,right=0)
    F=np.array(v['flux']);E=np.array(v['flux_error']);from scipy.interpolate import CubicSpline
    f=CubicSpline(wl,F,axis=1)(g)*1e3 # erg/s/cm2/nm
    num=(f*T*g).sum(1);den=(3.631e-20*C/g**2*T*g).sum();return -2.5*np.log10(num/den)
def cat(field):
    v=Table.read(f'gavo_{field}.vot');v['g']=synth(v,'g');v['r']=synth(v,'r');return v
def rclip(A,y,w,n=8,k=3):
    m=np.isfinite(y)&np.isfinite(A).all(1)
    for _ in range(n):
        s=np.sqrt(w[m]);p=np.linalg.lstsq(A[m]*s[:,None],y[m]*s,rcond=None)[0];r=y-A@p;sd=1.4826*np.median(abs(r[m]-np.median(r[m])));m=np.isfinite(r)&(abs(r)<k*sd)
    return p,m,r,sd
