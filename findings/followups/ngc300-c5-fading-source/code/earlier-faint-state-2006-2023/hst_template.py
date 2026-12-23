import numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from astropy.nddata import Cutout2D

for b,f in zip(('F606W','F814W'),('hst/jcfp02010_drc.fits','hst/jcfp02020_drc.fits')):
    h=fits.open(f);H=h[1].header;W=WCS(H,h);x,y=W.world_to_pixel_values(13.8001418,-37.7346935)
    k=Cutout2D(h[1].data,(x,y),1600,wcs=W);O=k.wcs.to_header()
    pf=(H.get('PHOTFLAM') or h[0].header['PHOTFLAM']);pl=(H.get('PHOTPLAM') or h[0].header['PHOTPLAM'])
    s=pf*pl**2/2.99792458e18*1e29  # uJy per e/s
    print(b,H['BUNIT'],pf,pl,'scale',s,W.proj_plane_pixel_scales()[0].to('arcsec'),x,y,'nan',np.isnan(k.data).sum())
    fits.PrimaryHDU((k.data*s).astype('f4'),O).writeto(f'hst/cut_{b}.fits',overwrite=True)
