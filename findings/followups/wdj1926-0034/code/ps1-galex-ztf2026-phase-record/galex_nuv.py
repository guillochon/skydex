"""GALEX NUV at the star: Poisson fit of point sources at Gaia positions (fixed) plus flat background."""
import numpy as np,pandas as pd,warnings;warnings.simplefilter('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import minimize
I=fits.open('galex/91-int.fits.gz')[0];w=WCS(I.header);R=fits.getdata('galex/91-rrhr.fits.gz');C=np.rint(I.data*R)
g=pd.read_csv('gaia_list.csv');X,Y=w.all_world2pix(g.ra,g.dec,0);g['x']=X;g['y']=Y
def psf(dx,dy,s,b=2.6):
    a=s/1.5/(2*np.sqrt(2**(1/b)-1));return (b-1)/np.pi/a**2*(1+(dx**2+dy**2)/a**2)**-b
def fit(x,y,fw,sh=(0,0),h=16,maxg=16.6,extra=True):
    cx,cy=int(round(x)),int(round(y));yy,xx=np.mgrid[cy-h:cy+h+1,cx-h:cx+h+1];D=C[yy,xx].ravel()
    q=g[(g.gmag<maxg)&(abs(g.x-cx)<h+3)&(abs(g.y-cy)<h+3)&(np.hypot(g.x-x,g.y-y)>.3)]
    P=[psf(xx-x-sh[0],yy-y-sh[1],fw).ravel()]+[psf(xx-a-sh[0],yy-b-sh[1],fw).ravel() for a,b in zip(q.x,q.y)]+[np.ones(D.size)]
    P=np.array(P);c=np.full(len(P),5.);c[-1]=D.mean()
    for _ in range(400): c*=(P@(D/np.maximum(c@P,1e-9)))/P.sum(1)
    L=lambda c:(D*np.log(np.maximum(c@P,1e-9))-c@P).sum()
    return c,L(c),q,P,D
s=g[g.source_id==4263267933419173376].iloc[0]
# PSF width and local shift from bright NUV stars in the field
B=g[(g.gmag<14.7)&(g.gmag>12.5)&(g.bp_rp<1.12)]
best=[]
for fw in (4.5,5,5.5,6,6.5,7):
  for sx in np.arange(-1.6,1.7,.4):
    for sy in np.arange(-1.6,1.7,.4):
        best.append((sum(fit(r.x,r.y,fw,(sx,sy),h=7,maxg=14.5)[1] for r in B.itertuples()),fw,sx,sy))
best.sort(reverse=True);print(len(B),best[:3]);fw,sh=best[0][1],best[0][2:]
def rep(x,y,**k):
    c,L,q,P,D=fit(x,y,fw,sh,**k);gr=np.arange(0,120,.5);pl=[]
    for v in gr:
        c2=c.copy();c2[0]=v
        for _ in range(60):
            m=(P@(D/np.maximum(c2@P,1e-9)))/P.sum(1);m[0]=1;c2*=m
        pl.append((D*np.log(np.maximum(c2@P,1e-9))-c2@P).sum())
    pl=np.array(pl);pl-=pl.max();ok=gr[pl>-.5];o2=gr[pl>-2];return c,q,gr[pl.argmax()],ok.min(),ok.max(),o2.min(),o2.max(),2*(-pl[0])
t=R[int(s.y),int(s.x)]
for mg in (15,16.6,17.7):
    c,q,b,l,h,l2,h2,ts=rep(s.x,s.y,maxg=mg);print('maxG',mg,'WD counts',b,(l,h),'2sig',(l2,h2),'TS',round(ts,1),'NUV',*(np.round(20.08-2.5*np.log10(np.array([b,l,h,h2])/t),2)),'others',dict(zip(q.gmag.round(2),c[1:-1].round(1))),'bg',c[-1].round(3))
# controls: blank positions next to equally close star geometry: same offset from 14.0-14.6 mag stars
o=[]
nb=g[abs(g.gmag-14.2576)<1.5]
for r in nb.itertuples():
    if abs(r.source_id-4263267933419175168)<2: continue
    for a in np.arange(0,360,60):
        x,y=r.x+9.35/1.5*np.cos(np.radians(a)),r.y+9.35/1.5*np.sin(np.radians(a))
        if g[(np.hypot(g.x-x,g.y-y)<4)&(g.gmag<17)].shape[0]: continue
        c=fit(x,y,fw,sh)[0];o.append(c[0])
o=np.array(o);print('controls',len(o),'median',np.median(o),'max',o.max(),'95%',np.percentile(o,95),'n>=8',(o>=8).sum())
