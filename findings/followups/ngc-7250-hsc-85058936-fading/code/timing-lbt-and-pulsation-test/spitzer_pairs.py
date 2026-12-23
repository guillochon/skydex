import glob,numpy as np,warnings,itertools; warnings.simplefilter('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy import ndimage as nd, optimize as op
RA,DE=334.583555,40.546721; C=np.cos(np.radians(DE)); S=(334.5829809,40.5491584)
g=np.arange(-30,30.01,.6); X,Y=np.meshgrid(g,g)  # E,N offsets from bright star
tx,ty=(RA-S[0])*C*3600,(DE-S[1])*3600; print('target offset from star',tx,ty,np.hypot(tx,ty))
for ch in '12':
  I={}
  for p in glob.glob(f'sp/SPITZER_I{ch}_*maic.fits'):
    h=fits.open(p)[0]; w=WCS(h.header); x,y=w.all_world2pix(S[0]+X/C/3600,S[1]+Y/3600,0); d=h.data.astype(float); a=nd.map_coordinates(np.nan_to_num(d),[y,x],order=3)
    sr=(w.proj_plane_pixel_scales()[0].value*3600)**2/4.2545e10*1e12 # uJy per pixel per MJy/sr
    I[p.split('_')[2]]=(h.header.get('MJD_OBS') or h.header.get('MJDMEAN') or 0,a*0.36/4.2545e10*1e12,h.header.get('PA',h.header.get('CROTA2')))
  ks=sorted(I,key=lambda k:I[k][0]); print('ch',ch,[(k,round(float(I[k][0]),1),I[k][2]) for k in ks])
  r=np.hypot(X,Y); an=(r>4)&(r<22); s=1.7/.6/2.355
  def meas(D,a,b):  # gaussian matched fit with plane, r<3"
    q=np.hypot(X-a,Y-b); m=q<3.6; A=np.c_[np.exp(-q[m]**2/2/.75**2)/(2*np.pi*(.75/.6)**2),np.ones(m.sum()),(X-a)[m],(Y-b)[m]]; return np.linalg.lstsq(A,D[m],rcond=None)[0][0]
  for a,b in itertools.combinations(ks,2):
    A,B=I[a][1],I[b][1]; doy=abs(((I[a][0]-I[b][0]+182)%365.25)-182)
    if doy>12 or abs(I[a][0]-I[b][0])<300: continue
    def res(p): z=nd.shift(B,p[:2],order=1)*p[2]+p[3]; return ((A-z)[an])
    f=op.least_squares(res,[0,0,1,0],loss='soft_l1',f_scale=.5); D=A-nd.shift(B,f.x[:2],order=3)*f.x[2]-f.x[3]
    R=np.hypot(tx,ty); th0=np.arctan2(ty,tx); ct=[meas(D,rr*np.cos(t),rr*np.sin(t)) for rr in (R-.8,R,R+.8) for t in th0+np.radians(np.arange(25,336,12))]
    print(ch,a,b,'dt %.0f'%(I[a][0]-I[b][0]),'target %.1f uJy, controls med %.1f mad %.1f'%(meas(D,tx,ty),np.median(ct),1.48*np.median(abs(ct-np.median(ct)))))
