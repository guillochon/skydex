import glob,numpy as np,warnings; warnings.simplefilter('ignore')
from astropy.io import fits; from astropy.table import Table; from scipy import ndimage as nd
ph={r['frame']:r for r in Table.read('lbt_phot.csv')}
res={}
for p in sorted(glob.glob('lbtcut/*.fits')):
  k=p[7:-5]
  if k not in ph or ph[k]['zp']<31.5: continue
  h=fits.open(p)[1]; d=h.data.astype('f8'); H=h.header; f=H['FILT']; bad=~np.isfinite(d)|(d>45000); d[bad]=60000; tx,ty=H['TX'],H['TY']; j=int(ty)
  # trail centre per row, then its linear trend
  ys=np.arange(j-70,j-2); cx=[]
  for y in ys:
    q=np.nonzero(bad[y,int(tx):int(tx)+25])[0]; cx.append(q.mean()+int(tx) if len(q)>2 else np.nan)
  cx=np.array(cx); g=np.isfinite(cx); c=np.polyfit(ys[g],cx[g],1); bd=nd.binary_dilation(bad,iterations=1)
  Y,X=np.mgrid[j-75:j+12,int(tx)-20:int(tx)+7].astype(float); xm=2*np.polyval(c,Y)-X
  im=nd.map_coordinates(d,[Y,X],order=1); mi=nd.map_coordinates(d,[Y,xm],order=1); bb=nd.map_coordinates(bd.astype(float),[Y,X],order=1)+nd.map_coordinates(bd.astype(float),[Y,xm],order=1)>.01
  df=np.where(bb,np.nan,im-mi); q=10**(-.4*(ph[k]['zp']-31.4)); fw=ph[k]['fwhm']/.224; s=fw/2.355
  def fit(x0,y0,nb):
    w=(abs(Y-y0)<8)&(X>x0-13)&np.isfinite(df); G=lambda a,b:(np.exp(-((X-a)**2+(Y-b)**2)/2/s**2)/(2*np.pi*s*s)/.85)[w]
    A=[G(x0,y0)]+([G(x0-5.36,y0)] if nb else [])+[np.ones(w.sum()),(X-x0)[w]/10,(Y-y0)[w]/10]; A=np.array(A).T; D=df[w]; u=np.ones(len(D),bool)
    for _ in range(4):
      cc,*_=np.linalg.lstsq(A[u],D[u],rcond=None); r=D-A@cc; u=abs(r)<4*1.48*np.median(abs(r))
    return cc[0]*q,cc[1]*q
  t=fit(tx,ty,True); ct=np.array([fit(tx,ty+dy,False)[0] for dy in np.arange(-62,-12,3)]); m=np.median(ct); e=1.48*np.median(abs(ct-m))
  print(k,f,ph[k]['fwhm'],'target %.0f nb %.0f ctl %.0f +- %.0f'%(t[0],t[1],m,e)); res.setdefault(f,[]).append((t[0]-m,e,t[1]))
for f,r in res.items():
  r=np.array(r); w=1/r[:,1]**2; print(f,'wmean %.0f +- %.0f  scatter-based %.0f; nb median %.0f'%((r[:,0]*w).sum()/w.sum(),w.sum()**-.5,r[:,0].std(ddof=1)/len(r)**.5,np.median(r[:,2])))
