"""Forced photometry on difference images at A, B, C: own registration, own controls."""
import numpy as np,glob,warnings,sys
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd
from scipy.optimize import minimize
from photutils.aperture import CircularAperture,CircularAnnulus,aperture_photometry
import pandas as pd
warnings.filterwarnings('ignore')
SRC=np.array([[64.041575,-24.062004],[64.042959,-24.062861],[64.047654,-24.068904]])
def load(f):
    h=fits.open(f);d=h[0].data.astype(float);hd=h[0].header;w=WCS(hd)
    if 'NJY' in hd: d=d*hd['NJY']; wt=h[1].data; d=np.where(wt>0.15*np.nanmax(wt),d,np.nan)   # nJy/pix
    else: d=np.where(d==0,np.nan,d)*hd['PIXSR']*1e15
    return d,w,hd
class Frame:
    def __init__(s,f,pix,half):
        s.pix=pix;s.n=int(2*half/pix)+1
        w=WCS(naxis=2);w.wcs.ctype=['RA---TAN','DEC--TAN'];w.wcs.crval=[64.0442,-24.0645];w.wcs.cdelt=[-pix/3600,pix/3600];w.wcs.crpix=[s.n/2+.5]*2
        s.w=w;s.d,s.iw,s.hd=load(f)
        yy,xx=np.mgrid[:s.n,:s.n];s.xx,s.yy=xx,yy;s.ra,s.de=w.pixel_to_world_values(xx,yy)
        s.x,s.y=s.iw.world_to_pixel_values(s.ra,s.de)
        from astropy.wcs.utils import proj_plane_pixel_scales
        s.sc=proj_plane_pixel_scales(s.iw)[0]*3600
        s.ok=np.isfinite(s.d);s.c=nd.spline_filter(np.where(s.ok,s.d,0),order=3)
        s.v=nd.map_coordinates(s.ok.astype(float),[s.y,s.x],order=1,cval=0)>.999
    def im(s,dx=0,dy=0):  # native-frame shifts in arcsec, output nJy per output pixel
        o=nd.map_coordinates(s.c,[s.y+dy/s.sc,s.x+dx/s.sc],order=3,prefilter=False)*(s.pix/s.sc)**2
        return np.where(s.v,o,np.nan)
def mask_src(fr,r=.5):
    m=np.ones((fr.n,fr.n),bool)
    for p in SRC:
        x,y=fr.w.world_to_pixel_values(*p);m&=np.hypot(fr.xx-x,fr.yy-y)>r/fr.pix
    return m
def diff(new,ref,sm,refimg=None,q=2):
    """new-ref on the common grid, matched in shift, scale and sky; the shift is fitted on a q-times coarser grid"""
    R=refimg if refimg is not None else ref.im()
    px=new.pix*q;g=lambda a:nd.gaussian_filter(np.nan_to_num(a),sm/px)
    m=mask_src(new)&np.isfinite(R)&new.v
    mm=nd.binary_erosion(m,iterations=int(3*sm/new.pix)+1)[::q,::q]
    # smooth before decimating
    pre=lambda a:nd.gaussian_filter(np.nan_to_num(a),sm/new.pix)
    Rg=pre(R)[::q,::q];thr=np.nanpercentile(Rg[mm],99.5);mm=mm&(Rg<thr)
    # smooth the new image in its native frame, then sample at trial shifts
    c=nd.spline_filter(nd.gaussian_filter(np.where(new.ok,new.d,0),sm/new.sc),order=3);yy,xx=new.y[::q,::q][mm],new.x[::q,::q][mm]
    A=np.c_[Rg[mm],np.ones(mm.sum())];f2=(new.pix/new.sc)**2;Ai=np.linalg.pinv(A)
    def res(p):
        N=nd.map_coordinates(c,[yy+p[1]/new.sc,xx+p[0]/new.sc],order=3,prefilter=False)*f2
        co=Ai@N;r=N-A@co
        for _ in range(2):
            s=1.4826*np.median(abs(r-np.median(r)));k=abs(r)<4*s;co=np.linalg.lstsq(A[k],N[k],rcond=None)[0];r=N-A@co
        return co,r
    s0=1.4826*np.median(abs(res([0,0])[1]));f=lambda p:np.sum(np.minimum(np.abs(res(p)[1])/s0,4))
    G=np.arange(-.15,.16,.05)
    st=min((f((a,b)),a,b) for a in G for b in G);b0=st[1:]
    z=minimize(f,b0,method='Nelder-Mead',options=dict(xatol=3e-4,fatol=1e-4*st[0],initial_simplex=[[b0[0]+u,b0[1]+v] for u,v in((0,0),(.02,0),(0,.02))]))
    co,r=res(z.x)
    D=(new.im(*z.x)-co[1])/co[0]-R
    return D,R,z.x,co[0]
def measure(D,R,fr,rad,r1,r2,ee,sm,lab,ntarget='ABC',inj=None):
    pos=np.array([fr.w.world_to_pixel_values(*p) for p in SRC])
    st=.44/fr.pix
    gy,gx=np.mgrid[8*0+30*0+1:fr.n/st-1,1:fr.n/st-1].reshape(2,-1)*st
    k=(np.min(np.hypot(gx[:,None]-pos[:,0],gy[:,None]-pos[:,1]),1)*fr.pix>.8)
    P=np.r_[pos,np.c_[gx[k],gy[k]]]
    def ap(I,P):
        nanm=~np.isfinite(I);J=np.where(nanm,0,I)
        a=CircularAperture(P,rad/fr.pix);an=CircularAnnulus(P,r1/fr.pix,r2/fr.pix)
        s=aperture_photometry(J,a)['aperture_sum'].value;b=aperture_photometry(J,an)['aperture_sum'].value
        bad=aperture_photometry(nanm.astype(float),CircularAperture(P,r2/fr.pix))['aperture_sum'].value>0
        v=(s-b/an.area*a.area)/ee;v[bad]=np.nan;return v
    v=ap(D,P)
    S=nd.map_coordinates(nd.gaussian_filter(np.nan_to_num(R),.07/fr.pix),[P[:,1],P[:,0]],order=1);S-=np.nanmedian(S[3:])
    dist=np.hypot(P[:,None,0]-pos[:,0],P[:,None,1]-pos[:,1])*fr.pix
    out=[]
    for i,s in enumerate('ABC'):
        c=(np.arange(len(P))>=3)&np.isfinite(v)&(S>.45*S[i])&(S<2.2*S[i])&(dist[:,i]<11)
        if c.sum()<15 or not np.isfinite(v[i]):out.append((lab,s,np.nan,np.nan,c.sum()));continue
        b=np.median(v[c]);sg=1.4826*np.median(abs(v[c]-b));out.append((lab,s,v[i]-b,sg,int(c.sum())))
    return out
