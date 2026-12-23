import sys,numpy as np,time
from astropy.io import fits
from astropy.wcs import WCS
from astropy.nddata import Cutout2D
from astropy.coordinates import SkyCoord
import astropy.units as u, os
from concurrent.futures import ThreadPoolExecutor
os.makedirs('hst',exist_ok=True)
c=SkyCoord(334.583555,40.546721,unit='deg'); B='https://stpubdata.s3.amazonaws.com/hst/public/'
def go(r):
  try:
    f=f'hst/{r}_cut.fits'
    if os.path.exists(f): return r,'have'
    with fits.open(f'{B}{r[:4]}/{r}/{r}_drc.fits' if r not in IR else f'{B}{r[:4]}/{r}/{r}_drz.fits',use_fsspec=True,lazy_load_hdus=True) as h:
      out=[fits.PrimaryHDU(header=h[0].header)]
      for e in ('SCI','WHT'):
        w=WCS(h['SCI'].header); x,y=[int(v) for v in w.world_to_pixel(c)]
        d=30/3600.; s=int(d/abs(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))))
        ny,nx=h[e].shape; y0,y1,x0,x1=max(0,y-s),min(ny,y+s),max(0,x-s),min(nx,x+s)
        a=h[e].section[y0:y1,x0:x1]
        hd=h['SCI'].header.copy() if e=='WHT' else h[e].header.copy(); hd['CRPIX1']-=x0; hd['CRPIX2']-=y0
        out.append(fits.ImageHDU(a,hd,name=e))
      fits.HDUList(out).writeto(f,overwrite=True)
      return r,a.shape,h[0].header.get('FILTER'),h['SCI'].header.get('PHOTFLAM')
  except Exception as e: return r,repr(e)[:200]
IR={'ic130a020','ic130b020','ic130e020'}
L=sys.argv[1:]
t=time.time()
with ThreadPoolExecutor(6) as p:
  for z in p.map(go,L): print(*z,round(time.time()-t))
