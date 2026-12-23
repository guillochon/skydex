# 24" cutouts of JWST i2d mosaics by HTTP range
import fsspec,numpy as np,warnings,sys
from astropy.io import fits
from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings('ignore')
B="https://stpubdata.s3.amazonaws.com/jwst/public/"
def n(p,o,t,f): return f"{B}jw{p}/L3/t/{o}/jw{p}-{o}_{t}_nircam_clear-{f}_i2d.fits"
J={'f150w_2026':n('06882','o054','t054','f150w'),'f210m_2026':n('06882','o054','t054','f210m'),'f300m_2026':n('06882','o054','t054','f300m'),'f444w_2026':n('06882','o054','t054','f444w'),
'f150w_2025':n('05890','o002','t002','f150w'),'f150w_2023':n('01208','o004','t002','f150w'),'f210m_2023':n('02883','o006','t003','f210m'),'f300m_2024':n('03538','o019','t003','f300m'),'f444w_2023':n('01208','o004','t002','f444w'),'f444w_2022':n('01176','o212','t009','f444w'),'f300m_2024b':n('03538','o018','t003','f300m'),'f210m_2023b':n('03538','o021','t003','f210m')}
def go(k):
    try:
        with fits.open(J[k],use_fsspec=True,fsspec_kwargs=dict(block_size=2**20,cache_type='readahead')) as h:
            s=h['SCI'];w=WCS(s.header);sc=np.sqrt(s.header['PIXAR_SR'])*206264.8
            x,y=w.world_to_pixel_values(64.0442,-24.0645);r=int(24/sc);x,y=int(x),int(y)
            x0,y0=max(x-r,0),max(y-r,0)
            d=s.section[y0:y+r,x0:x+r].astype('f4')
            hd=w[y0:y+r,x0:x+r].to_header()
            hd['PIXSR']=s.header['PIXAR_SR'];hd['MJD']=h[0].header.get('EXPMID',0) ;hd['PAV3']=h[0].header.get('PA_V3',h[1].header.get('PA_V3',0))
            fits.writeto(f'cut/{k}.fits',d,hd,overwrite=True)
        return k,d.shape,sc
    except Exception as e: return k,repr(e)[:200]
import os;os.makedirs('cut',exist_ok=True)
with ThreadPoolExecutor(6) as p:
    for r in p.map(go,J):print(*r,flush=True)
