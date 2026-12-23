import requests,numpy as np,json
from astropy.io import fits
# DESI via HEALPix coadd file listing is heavy -> SPARCL
try:
    from sparcl.client import SparclClient
    c=SparclClient();r=c.find(outfields=['sparcl_id','specid','redshift','data_release'],constraints={'specid':[39633009443343296]});print(r.records);d=c.retrieve([x['sparcl_id'] for x in r.records],include=['wavelength','flux','ivar','model','redshift','data_release']);
    for i,x in enumerate(d.records):np.savez(f'raw/desi_J0738_{i}.npz',w=x.wavelength,f=x.flux,iv=x.ivar,m=x.model);print(x.data_release,x.redshift,len(x.flux))
except Exception as e:print('sparcl',repr(e)[:300])
u='https://data.sdss.org/sas/dr17/sdss/spectro/redux/v5_13_2/spectra/lite/6006/spec-6006-56105-0564.fits'
r=requests.get(u,timeout=60);open('raw/sdss_J1346.fits','wb').write(r.content);print(r.status_code,len(r.content))
h=fits.open('raw/sdss_J1346.fits');
for l in h[3].data:
    if l['LINENAME'].strip() in('[O_II] 3725','[O_II] 3727','H_beta','[O_III] 5007','[O_I] 6300','H_alpha','[N_II] 6583','[S_II] 6716','[S_II] 6730','[Ne_V] 3425','He_II 4685'):print(l['LINENAME'],round(l['LINEAREA'],1),'+-',round(l['LINEAREA_ERR'],1),'EW',round(l['LINEEW'],2),round(l['LINEEW_ERR'],2),'sig',round(l['LINESIGMA']))
