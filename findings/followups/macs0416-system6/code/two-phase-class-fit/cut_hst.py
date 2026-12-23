import fsspec,numpy as np,warnings,csv
from astropy.io import fits
from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings('ignore')
rows=[r for r in csv.reader(open('ir_visits.csv')) if r[1] in('F105W','F125W','F160W','F140W','F110W') and r[2][-1]=='0' and r[0]<'2026']
def go(r):
    o=r[2];u=f"https://stpubdata.s3.amazonaws.com/hst/public/{o[:4]}/{o}/{o}_drz.fits"
    try:
        with fits.open(u,use_fsspec=True,fsspec_kwargs=dict(block_size=2**20,cache_type='readahead')) as h:
            s=h['SCI'];w=WCS(s.header);sc=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600
            x,y=w.world_to_pixel_values(64.0442,-24.0645);q=int(22/sc);x,y=int(x),int(y)
            x0,y0=max(x-q,0),max(y-q,0)
            d=s.section[y0:y+q,x0:x+q].astype('f4');wt=h['WHT'].section[y0:y+q,x0:x+q].astype('f4')
            hd=w[y0:y+q,x0:x+q].to_header();p=h[0].header
            g=lambda k:p.get(k,s.header.get(k))
            zp=1e32*g('PHOTFLAM')*g('PHOTPLAM')**2/2.99792458e18
            hd['NJY']=zp;hd['MJD']=(g('EXPSTART')+g('EXPEND'))/2;hd['PAV3']=g('PA_V3') or 0;hd['EXPT']=g('EXPTIME');hd['UNIT']=str(s.header.get('BUNIT'))
            fits.HDUList([fits.PrimaryHDU(d,hd),fits.ImageHDU(wt)]).writeto(f'cut/h_{r[1].lower()}_{r[0]}_{o}.fits',overwrite=True)
        return o,r[1],r[0],r[3],d.shape,round(sc,4),round(hd['MJD'],2),round(hd['PAV3'],1),hd['UNIT'],round(zp,2)
    except Exception as e:return o,r[1],r[0],repr(e)[:150]
with ThreadPoolExecutor(10) as p:
    for r in p.map(go,rows):print(*r,flush=True)
