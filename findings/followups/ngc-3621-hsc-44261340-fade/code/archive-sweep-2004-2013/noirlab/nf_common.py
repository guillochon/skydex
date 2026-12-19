import numpy as np, warnings
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
warnings.simplefilter('ignore', FITSFixedWarning)
RA, DEC = 169.553735, -32.828286
def tan_wcs(h):
    h = h.copy()
    for k in list(h.keys()):
        if k.startswith('WAT') : del h[k]
    h['CTYPE1'] = 'RA---TAN'; h['CTYPE2'] = 'DEC--TAN'
    return WCS(h)
def find_ext(hdul, ra=RA, dec=DEC, margin=0):
    for i, e in enumerate(hdul[1:], 1):
        w = tan_wcs(e.header); x, y = w.all_world2pix(ra, dec, 0)
        ny, nx = e.header['NAXIS2'], e.header['NAXIS1']
        if margin <= x < nx - margin and margin <= y < ny - margin: return i, float(x), float(y)
    return None, None, None
