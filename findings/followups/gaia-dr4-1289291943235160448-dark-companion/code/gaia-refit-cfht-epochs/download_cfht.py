"""CFHT r images from CADC (786 MB each, whole mosaic). Keep the detector that holds the star, then run measure.py on it."""
import os,requests
from astropy.io import fits
os.makedirs('cut',exist_ok=True)
for o,ccd in(('2610276','ccd32'),('2610485','ccd07'),('2771840','ccd19')):
    r=requests.get(f'https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?ID=cadc:CFHT/{o}p.fits.fz',timeout=600);r.raise_for_status();open('full.fits','wb').write(r.content)
    with fits.open('full.fits') as h:fits.HDUList([fits.PrimaryHDU(header=h[0].header),fits.ImageHDU(h[ccd].data,h[ccd].header)]).writeto(f'cut/chip_{o}.fits',overwrite=True)
    os.remove('full.fits')
