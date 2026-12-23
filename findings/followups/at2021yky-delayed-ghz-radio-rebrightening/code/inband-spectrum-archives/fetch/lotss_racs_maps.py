import requests,numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor as X
J={'lotss_high':('astron.nl/P/lotss_dr3_high',0.1),'lotss2_high':('astron.nl/P/lotss_dr2_high',0.1),'racs_low':('CSIRO/P/RACS/low/I',0.4),'racs_mid':('CSIRO/P/RACS/mid/I',0.4)}
def f(k):
    r=requests.get('https://alasky.cds.unistra.fr/hips-image-services/hips2fits',params=dict(hips=J[k][0],ra=16.959277,dec=27.314787,fov=J[k][1],width=360,height=360,projection='SIN',format='fits'),timeout=80)
    open(f'raw/{k}.fits','wb').write(r.content);return k,r.status_code,len(r.content)
with X(4) as e:
    for o in e.map(f,J):
        print(o)
        try:
            h=fits.open(f'raw/{o[0]}.fits')[0];d=np.squeeze(h.data)*1e3;x,y=[int(round(float(q))) for q in WCS(h.header).celestial.all_world2pix(16.959277,27.314787,0)]
            print(h.header.get('BUNIT'),np.round(d[y-3:y+4,x-3:x+4],2),'mad',1.4826*np.nanmedian(abs(d-np.nanmedian(d))))
        except Exception as z:print(z)
