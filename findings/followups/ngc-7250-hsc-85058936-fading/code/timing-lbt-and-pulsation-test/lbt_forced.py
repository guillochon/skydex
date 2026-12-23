import glob,numpy as np,warnings; warnings.simplefilter('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table; from scipy import ndimage as nd
ps=Table.read('ps1.csv',format='csv'); col={'V':('gMeanPSFMag','rMeanPSFMag'),'R':('rMeanPSFMag','rMeanPSFMag'),'I':('iMeanPSFMag','iMeanPSFMag'),'B':('gMeanPSFMag','gMeanPSFMag')}
DEC=np.cos(np.radians(40.5467))
# known HST offsets (arcsec E,N) of the bright-blue neighbour
NB=(1.18,0.0)
import sys
def load(p):
  h=fits.open(p)[1]; d=h.data.astype('f8'); H=h.header; return d,H
def topix(H,ra,de):
  w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[H['OCRVAL1'],H['OCRVAL2']]; w.wcs.crpix=[H['OCRPIX1'],H['OCRPIX2']]; w.wcs.cd=[[H['OCD1_1'],H['OCD1_2']],[H['OCD2_1'],H['OCD2_2']]]
  gx,gy=w.all_world2pix(ra,de,0); tx,ty=w.all_world2pix(334.583555,40.546721,0); u=(gx-tx)/1000; v=(gy-ty)/1000
  F=np.array([np.ones_like(u),u,v,u*u,u*v,v*v]); cx=[H[f'CX{j}'] for j in range(6)]; cy=[H[f'CY{j}'] for j in range(6)]
  return cx@F-H['X0'],cy@F-H['Y0']
def shift(P,dx,dy): return nd.shift(P,(dy,dx),order=3)
R=[]
for p in sorted(glob.glob('lbtcut/*.fits')):
  d,H=load(p); f=H['FILT']
  if f=='B': continue
  m=(np.ma.filled(ps[col[f][0]].astype(float),99)+np.ma.filled(ps[col[f][1]].astype(float),99))/2
  ok=(m>17.5)&(m<20.8); x,y=topix(H,np.array(ps['raMean']),np.array(ps['decMean'])); ok&=(x>20)&(x<480)&(y>20)&(y<480)
  bad=(d>45000)|~np.isfinite(d); d[bad]=60000; bad=nd.binary_dilation(bad,iterations=2)
  st=[]; zs=[]
  for a,b,mm in zip(x[ok],y[ok],m[ok]):
    i,j=int(round(a)),int(round(b)); c=d[j-13:j+14,i-13:i+14]
    if c.shape!=(27,27) or bad[j-13:j+14,i-13:i+14].any(): continue
    yy,xx=np.mgrid[-13:14,-13:14]; rr=np.hypot(xx,yy); c=c-np.median(c[rr>10]); u=v=0
    for _ in range(15):
      W=np.exp(-((xx-u)**2+(yy-v)**2)/8)*c; t=W.sum(); u+=2*(W*(xx-u)).sum()/t; v+=2*(W*(yy-v)).sum()/t
      if abs(u)>4 or abs(v)>4 or not np.isfinite(u): break
    if not(abs(u)<4 and abs(v)<4): continue
    F=c[np.hypot(xx-u,yy-v)<9].sum()
    if F<=0: continue
    st.append(shift(c,-u,-v)/F); zs.append((mm+2.5*np.log10(F),F,u+i-a,v+j-b))
  if len(st)<3: print(p,'few stars',len(st)); continue
  zs=np.array(zs); zp=np.median(zs[:,0]); k=abs(zs[:,0]-zp)<.25
  P=np.median(np.array(st)[k],0); P[np.hypot(xx,yy)>11]=0; P/=P[np.hypot(xx,yy)<9].sum(); sc=1.48*np.median(abs(zs[k,0]-zp)); ax,ay=np.median(zs[k,2]),np.median(zs[k,3])
  fw=2*np.sqrt((P>P.max()/2).sum()/np.pi)
  tx,ty=H['TX']+ax,H['TY']+ay; q=10**(-.4*(zp-31.4))  # nJy per ADU
  def fit(X,Y,nb=True,img=d):
    i,j=int(round(X)),int(round(Y)); x0=i-14;x1=i+9; s=np.s_[j-9:j+10,x0:x1]; g=~bad[s]; Yy,Xx=np.mgrid[j-9:j+10,x0:x1]
    def ps_(a,b):
      Z=np.zeros((61,61)); Z[17:44,17:44]=P; Z=shift(Z,a-i,b-j); return Z[30-9:30+10,30-14:30+9]
    a=(Xx-X)/10;b=(Yy-Y)/10
    # distance to trail edge term: per-column profile (separable) + smooth 2-D poly
    A=[ps_(X,Y)]
    if nb: A.append(ps_(X-1.20/.224,Y))
    A+= [np.ones_like(a),a,b,a*a,a*b,b*b,a**3,a*a*b,a*b*b]
    A=np.array([z[g] for z in A]).T; D=img[s][g]; c,*_=np.linalg.lstsq(A,D,rcond=None); r=D-A@c; r0=1.48*np.median(abs(r-np.median(r))); w=abs(r)<4*r0
    c,*_=np.linalg.lstsq(A[w],D[w],rcond=None); C=np.linalg.inv(A[w].T@A[w])*r0**2
    return c[0]*q,np.sqrt(C[0,0])*q,(c[1]*q if nb else 0),g.sum(),A[:,0].sum()
  t=fit(tx,ty); ct=[]
  for dy in [-60,-55,-50,-45,-40,-35,-30,-25,-20,-15,-11]:
    try: ct.append(fit(tx,ty+dy,False)[0])
    except Exception: pass
  ct=np.array(ct)
  R.append((p[7:-5],f,round(zp,2),round(sc,3),int(k.sum()),round(fw*.224,2),*[round(float(v),2) for v in t],round(np.median(ct)),round(1.48*np.median(abs(ct-np.median(ct))))))
  print(*R[-1])
Table(rows=R,names='frame filt zp zpsc nstar fwhm flux err nbflux npix psffrac ctl ctl_mad'.split()).write('lbt_phot.csv',overwrite=True)
