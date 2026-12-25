from astropy.io import fits
import numpy as np
B='https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/sv1/other/218/21872/'
T=39627792937126884
h=fits.open(B+'coadd-sv1-other-21872.fits',use_fsspec=True)
fm=h['FIBERMAP'].data;i=int(np.where(fm['TARGETID']==T)[0][0]);o={}
print({k:str(fm[k][i]) for k in fm.names if k in('DESI_TARGET','SV1_DESI_TARGET','SV1_MWS_TARGET','SV1_SCND_TARGET','COADD_NUMEXP','COADD_NUMNIGHT','MEAN_MJD','MIN_MJD','MAX_MJD','FLUX_G','FLUX_R','FLUX_Z','EBV','MEAN_FIBER_RA','MEAN_FIBER_DEC')})
for b in 'BRZ':
    o['w'+b]=h[b+'_WAVELENGTH'].data
    for k in ['FLUX','IVAR','MASK']:o[k[0].lower()+b]=h[f'{b}_{k}'].section[i]
    o['R'+b]=h[f'{b}_RESOLUTION'].section[i]
np.savez('desi.npz',**o)
for b in 'BRZ':print(b,np.nanmedian(o['f'+b]*np.sqrt(o['i'+b])))
