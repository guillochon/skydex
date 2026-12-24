# aperture NUV of B on the AIS image, calibrated against the pipeline's own catalogue
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
I=fits.open('raw/B_nd-int.fits.gz')[0];S=fits.open('raw/B_nd-skybg.fits.gz')[0].data;F=fits.open('raw/B_nd-flags.fits.gz')[0]
w=WCS(I.header);d=I.data;ex=I.header.get('EXPTIME');print('exp',ex,I.header.get('DATE-OBS'),d.shape)
# proper motion to 2011.9 from 2017.5
ra=32.3146041674-(-4.36e-3/3600/np.cos(np.radians(38.07)))*5.6;de=38.0737052563+37.03e-3/3600*5.6
x,y=w.all_world2pix(ra,de,0);print('pix',x,y,'offaxis deg',np.hypot(x-w.wcs.crpix[0],y-w.wcs.crpix[1])*1.5/3600)
yy,xx=np.indices(d.shape)
def ap(x,y,r):
    X,Y=int(x),int(y);s=np.s_[max(Y-40,0):Y+41,max(X-40,0):X+41];rr=np.hypot(xx[s]-x,yy[s]-y)*1.5
    net=d[s]-S[s];b=(rr>40)&(rr<58);return net[rr<r].sum(),np.median(d[s][b]),net[b].mean()*(rr<r).sum(),(S[s][rr<r]).sum()
X,Y=int(x),int(y);print(np.round(d[Y-8:Y+9,X-8:X+9],3)); print('flag',F.data[int(Y*F.data.shape[0]/d.shape[0]),int(X*F.data.shape[1]/d.shape[1])])
c=fits.open('raw/B_xd-mcat.fits.gz')[1].data;n=[k for k in c.names if 'nuv' in k.lower()]
cx,cy=w.all_world2pix(c['alpha_j2000'],c['delta_j2000'],0);r=np.hypot(cx-x,cy-y)*1.5;i=np.argsort(r)[:4]
for k in i:print('mcat',r[k].round(1),{q:c[q][k] for q in ('nuv_mag','nuv_magerr','fuv_mag','nuv_flux_aper_4','nuv_artifact','fov_radius') if q in c.names})
off=np.hypot(cx-x,cy-y)*1.5
m=(c['nuv_mag']>14.5)&(c['nuv_mag']<18)&(c['nuv_magerr']<.05)&(abs(c['fov_radius']-c['fov_radius'][i[0]])<.12)
for R in (9,12.8,17.3):
    z=[c['nuv_mag'][k]+2.5*np.log10(ap(cx[k],cy[k],R)[0]) for k in np.where(m)[0]];z=np.array(z);z=z[np.isfinite(z)];zp=np.median(z);sc=1.48*np.median(abs(z-zp))
    f=ap(x,y,R);print('R',R,'n',len(z),'zp %.3f sc %.3f'%(zp,sc),'mag %.3f stat %.3f'%(zp-2.5*np.log10(f[0]),1.086/np.sqrt(f[0]*ex)),f)
# nominal zp 20.08; nonlinearity small below 100 ct/s
