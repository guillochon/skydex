import numpy as np,warnings; warnings.simplefilter('ignore')
from astropy.io import fits; from astropy.wcs import WCS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Sg={}; allc=[]; allt=[]; fig,ax=plt.subplots(1,3,figsize=(15,5))
C0={'ic130a020':(183.69,105.89),'ic130b020':(183.33,105.71),'ic130e020':(183.40,106.18)}
for z,(v,c) in enumerate(C0.items()):
  h=fits.open(f'hst/{v}_cut.fits'); d=np.nan_to_num(h['SCI'].data.astype(float)); w=WCS(h['SCI'].header); (tx,ty),=w.all_world2pix([[334.583555,40.546721]],0); q=h[0].header['PHOTFNU']*1e9; Y,X=np.mgrid[0:d.shape[0],0:d.shape[1]].astype(float)
  # spike angle near target: ridge
  R=np.hypot(tx-c[0],ty-c[1]); th=np.arctan2(ty-c[1],tx-c[0]); 
  from scipy import ndimage as nd
  # subpixel ridge angle for each of 4 spikes from radius .6-1.4R
  tt=np.radians(np.arange(0,360,.1)); rs=R*np.arange(.6,1.4,.02); pol=np.median(np.array([nd.map_coordinates(d,[c[1]+r*np.sin(tt),c[0]+r*np.cos(tt)],order=1) for r in rs]),0)
  pk=[]; pp=pol.copy()
  for _ in range(4): i=pp.argmax(); pk.append(tt[i]); pp[abs((tt-tt[i]+np.pi)%(2*np.pi)-np.pi)<np.radians(25)]=0
  n=min(pk,key=lambda a:abs((a-th+np.pi)%(2*np.pi)-np.pi)); off=R*np.sin(th-n); al=R*np.cos(th-n)
  def fit(a,b,im=d,n=5):
    i,j=int(round(a)),int(round(b)); S=np.s_[j-n:j+n+1,i-n:i+n+1]; x,y=X[S]-a,Y[S]-b; r=np.hypot(x,y); g=(r<4.6); s=.62; P=np.exp(-r**2/2/s**2)/(2*np.pi*s*s)*.62+np.exp(-r**2/2/1.6**2)/(2*np.pi*1.6**2)*.38
    A=np.c_[P[g],np.ones(g.sum()),x[g],y[g],x[g]**2,x[g]*y[g],y[g]**2]; return np.linalg.lstsq(A,im[S][g],rcond=None)[0][0]*q/.88
  ct=[]
  for a in pk:
    for sg in(1,-1):
      for r in al*np.arange(.75,1.3,.05):
        if a==n and sg*off*off>0 and np.sign(sg*off)==np.sign(off) and abs(r-al)<.12*al: continue
        x,y=c[0]+r*np.cos(a)-sg*off*np.sin(a),c[1]+r*np.sin(a)+sg*off*np.cos(a)
        if 8<x<d.shape[1]-8 and 8<y<d.shape[0]-8: ct.append(fit(x,y))
        else: ct.append(np.nan)
  ct=np.array(ct); print(v,'spikes deg',np.degrees(pk).round(1),'perp offset px %.2f radius px %.1f'%(off,al),'target %.0f'%fit(tx,ty),'controls',np.isfinite(ct).sum(),'med %.0f mad %.0f'%(np.nanmedian(ct),1.48*np.nanmedian(abs(ct-np.nanmedian(ct)))),np.nanpercentile(ct,[5,16,84,95]).round())
  allc.append(ct); allt.append(fit(tx,ty)); cc=d[int(ty)-20:int(ty)+21,int(tx)-20:int(tx)+21]; ax[z].imshow(cc,origin='lower',vmin=np.percentile(cc,5),vmax=np.percentile(cc,93),cmap='gray_r'); ax[z].plot(20+tx%1,20+ty%1,'ro',mfc='none',ms=16)
if len({len(x) for x in allc})==1:
  m=np.nanmean(allc,0); print('mean of 3: target %.0f'%np.mean(allt),'control med %.0f mad %.0f'%(np.nanmedian(m),1.48*np.nanmedian(abs(m-np.nanmedian(m)))),'corr',np.ma.corrcoef(np.ma.masked_invalid(np.array(allc)))[0,1:])
plt.savefig('ir.png',dpi=50)
