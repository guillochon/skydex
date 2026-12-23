import sys,numpy as np
from astropy.io import fits; from astropy.wcs import WCS
import warnings;warnings.filterwarnings('ignore')
f=sys.argv[1];h=int(sys.argv[2])
u=f'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/{f}.fits'
with fits.open(u,use_fsspec=True,fsspec_kwargs=dict(block_size=2**21)) as H:
    P=H[0].header; print(f,P.get('FILTER1'),P.get('FILTER2'),P.get('DATE-OBS'),P.get('TIME-OBS'),P.get('EXPTIME'),P.get('PHOTFLAM'),P.get('PHOTPLAM'),P.get('TARGNAME'),P.get('WCSNAME'))
    s=H['SCI',1];w=WCS(s.header); 
    print(s.shape,s.header.get('PHOTFLAM'),s.header.get('PHOTPLAM'),s.header.get('BUNIT'),s.header.get('WCSNAME'),s.header.get('CRDER1'))
    x,y=[int(round(float(v))) for v in w.wcs_world2pix(150.32305,2.4491,0)]; print(x,y)
    a=slice(max(y-h,0),y+h);b=slice(max(x-h,0),x+h)
    hd=w.slice((a,b)).to_header()
    for k in('PHOTFLAM','PHOTPLAM','EXPTIME'): hd[k]=P.get(k) or s.header.get(k)
    L=[fits.PrimaryHDU(np.array(s.section[a,b]),hd)]
    for e in('WHT','CTX'):
        try: L.append(fits.ImageHDU(np.array(H[e,1].section[a,b]),name=e))
        except Exception as z: print(e,z)
    fits.HDUList(L).writeto(f'cut_{f}.fits',overwrite=True)
