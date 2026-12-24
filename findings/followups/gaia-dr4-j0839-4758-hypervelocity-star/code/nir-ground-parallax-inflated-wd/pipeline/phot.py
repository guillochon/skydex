"""Forced aperture photometry of J0839-4758 and Gaia field stars on VVVX/VPHAS+ pawprints; 2MASS zero points; injection test."""
import csv,glob,warnings,sys,json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
warnings.filterwarnings('ignore')
RA0,DE0=129.96091,-47.974965; cd=np.cos(np.radians(DE0)); TID=5329230094152932864
def fl(x):
    try: return float(x)
    except: return np.nan
G=list(csv.DictReader(open('gaia_field.csv')))
g={k:np.array([fl(r[k]) for r in G]) for k in ('ra','dec','pmra','pmdec','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','parallax','parallax_error','ruwe')}
g['id']=np.array([int(r['source_id']) for r in G]); gm=g['phot_g_mean_mag']
def prop(ep,i=slice(None)):
    pr=np.nan_to_num(g['pmra'][i]);pd=np.nan_to_num(g['pmdec'][i]);dt=ep-2017.5
    return g['ra'][i]+pr*dt/3.6e6/cd, g['dec'][i]+pd*dt/3.6e6
tm=list(csv.DictReader(open('tmass.csv')))
T={k:np.array([fl(r[k]) for r in tm]) for k in('ra','dec','j_m','h_m','k_m','j_cmsig','h_cmsig','k_cmsig')};tq=np.array([r['ph_qual'] for r in tm]);tc=np.array([r['cc_flg'] for r in tm])
def cen(a,x,y,s=1.6,n=10):
    """Gaussian-weighted centroid, iterated; also returns success"""
    x0,y0=x,y
    for _ in range(n):
        ix,iy=int(round(x)),int(round(y));h=5
        if ix<h+8 or iy<h+8 or ix>=a.shape[1]-h-8 or iy>=a.shape[0]-h-8:return np.nan,np.nan
        yy,xx=np.mgrid[iy-h:iy+h+1,ix-h:ix+h+1];c=a[iy-h:iy+h+1,ix-h:ix+h+1]
        w=np.exp(-((xx-x)**2+(yy-y)**2)/2/s**2);f=c*w;S=f.sum()
        if S<=0:return np.nan,np.nan
        dx=2*(f*(xx-x)).sum()/S;dy=2*(f*(yy-y)).sum()/S;x+=dx;y+=dy
        if abs(x-x0)>4 or abs(y-y0)>4:return np.nan,np.nan
        if abs(dx)+abs(dy)<1e-3:break
    return x,y
def load(f):
    h=fits.open(f)
    for x in h:
        if x.data is not None and x.data.ndim==2:
            a=x.data.astype(float);w=WCS(x.header);p=w.world_to_pixel_values(RA0,DE0)
            if 30<p[0]<a.shape[1]-30 and 30<p[1]<a.shape[0]-30:
                H=h[0].header.copy();mjd=float(f.replace('\\','/').split('/')[-1].split('_')[-2]);return a,w,x.header,mjd
def bkg(a,x,y,r1,r2):
    h=int(r2)+1;ix,iy=int(round(x)),int(round(y))
    c=a[iy-h:iy+h+1,ix-h:ix+h+1];yy,xx=np.mgrid[iy-h:iy+h+1,ix-h:ix+h+1];r=np.hypot(xx-x,yy-y);v=c[(r>r1)&(r<r2)]
    m=np.median(v);s=1.4826*np.median(abs(v-m))
    for _ in range(5):
        k=(v>m-3*s)&(v<m+2.5*s);v=v[k];m=np.median(v);s=v.std()
    return m,s
sub=(np.arange(10)+.5)/10-.5
def ap(a,x,y,r):
    h=int(r)+2;ix,iy=int(round(x)),int(round(y));yy,xx=np.mgrid[iy-h:iy+h+1,ix-h:ix+h+1]
    if iy-h<0 or ix-h<0 or iy+h+1>a.shape[0] or ix+h+1>a.shape[1]: return np.nan,np.nan
    X=(xx[...,None,None]+sub[:,None]-x);Y=(yy[...,None,None]+sub[None,:]-y)
    w=((X**2+Y**2)<r*r).mean((-1,-2));return (w*a[iy-h:iy+h+1,ix-h:ix+h+1]).sum(),w.sum()
def astrom(a,w,ep):
    """linear local fit of measured pixel centroids of isolated Gaia stars -> model pixels at epoch"""
    ra,de=prop(ep);x,y=w.world_to_pixel_values(ra,de)
    tr=cKDTree(np.c_[x,y]);use=(gm>15.)&(gm<18.6)&(g['ruwe']<1.3)&(x>40)&(y>40)&(x<a.shape[1]-40)&(y<a.shape[0]-40)
    P=[]
    for i in np.where(use)[0]:
        if len(tr.query_ball_point((x[i],y[i]),10))>1:continue
        b=bkg(a,x[i],y[i],14,24)[0];c=cen(a-b,x[i],y[i])
        if np.isfinite(c[0]):P.append((x[i],y[i],*c))
    P=np.array(P);A=np.c_[np.ones(len(P)),P[:,0]-x.mean(),P[:,1]-y.mean()];k=np.ones(len(P),bool)
    for _ in range(8):
        C=np.linalg.lstsq(A[k],P[k,2:]-P[k,:2],rcond=None)[0];R=P[:,2:]-P[:,:2]-A@C;s=1.4826*np.median(abs(R[k]),0);k=(abs(R)<3.5*np.maximum(s,.01)).all(1)
    f=lambda X,Y:np.c_[X,Y]+np.c_[np.ones(np.size(X)),np.atleast_1d(X)-x.mean(),np.atleast_1d(Y)-y.mean()]@C
    return f,s,k.sum(),x,y,tr
