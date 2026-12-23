import numpy as np,warnings; warnings.simplefilter('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy import ndimage as nd
rat=[]
for v in('ic130a020','ic130b020','ic130e020'):
  h=fits.open(f'hst/{v}_cut.fits'); d=np.nan_to_num(h['SCI'].data.astype(float)); q=h[0].header['PHOTFNU']*1e9; Y,X=np.mgrid[0:d.shape[0],0:d.shape[1]].astype(float); sm=nd.gaussian_filter(d,.7); pk=(sm==nd.maximum_filter(sm,17)); y,x=np.nonzero(pk)
  for a,b in zip(x,y):
    if not(12<a<d.shape[1]-12 and 12<b<d.shape[0]-12) or np.hypot(a-183,b-105)<60: continue
    S=np.s_[b-11:b+12,a-11:a+12]; c=d[S]; r=np.hypot(X[S]-a,Y[S]-b); bg=np.median(c[(r>7)&(r<11)]); n=1.48*np.median(abs(c[(r>7)&(r<11)]-bg)); c=c-bg; p=c[r<3.2]; m=r<2.5; u=a+(c*(X[S]-a))[m].sum()/c[m].sum(); w=b+(c*(Y[S]-b))[m].sum()/c[m].sum()
    f=c[np.hypot(X[S]-u,Y[S]-w)<3.13].sum()  # 0.4" aperture, EE ~0.84
    if f/n<150 or not .35<c[np.hypot(X[S]-u,Y[S]-w)<1.6].sum()/f or f*q>2e5: continue
    if c[np.hypot(X[S]-u,Y[S]-w)<1.2].sum()/f<.45: continue
    n5=5; i,j=int(round(u)),int(round(w)); Q=np.s_[j-5:j+6,i-5:i+6]; xx,yy=X[Q]-u,Y[Q]-w; r=np.hypot(xx,yy); g=r<4.6; s=.62; P=np.exp(-r**2/2/s**2)/(2*np.pi*s*s)*.62+np.exp(-r**2/2/1.6**2)/(2*np.pi*1.6**2)*.38
    A=np.c_[P[g],np.ones(g.sum()),xx[g],yy[g],xx[g]**2,(xx*yy)[g],yy[g]**2]; F=np.linalg.lstsq(A,d[Q][g],rcond=None)[0][0]*q/.88; rat.append((v,round(u),round(w),round(f*q/.84),round(F/(f*q/.84),3)))
R=np.array([r[4] for r in rat]); print(len(R),'fit/aperture median',np.median(R),'16-84',np.percentile(R,[16,84])); print(rat[:12])
