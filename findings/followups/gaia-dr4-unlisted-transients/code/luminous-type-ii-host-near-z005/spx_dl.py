import io,os,csv,time,numpy as np,requests,warnings;warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
RA,DE=310.4124166,-61.3122103
def f(u):
    path=u.replace('ibe/data/','');fn='cut/'+os.path.basename(path)
    if os.path.exists(fn):return 'skip'
    for a in range(4):
        try:
            r=requests.get('https://irsa.ipac.caltech.edu/ibe/cutout',params=dict(ra=RA,dec=DE,size=0.035,path=path),timeout=60);r.raise_for_status()
            h=fits.open(io.BytesIO(r.content));hd=h['IMAGE'].header
            x,y=WCS(hd).all_world2pix(RA,DE,0);xa,ya=x+1-hd['CRPIX1A'],y+1-hd['CRPIX2A'];e=h['EPSF'].data
            bx=int(np.clip(xa//e['XWIDTH'][0],0,20));by=int(np.clip(ya//e['YWIDTH'][0],0,20))
            k=(abs(e['BINX']-bx)<=1)&(abs(e['BINY']-by)<=1)
            fits.HDUList([h[0],h['IMAGE'],h['FLAGS'],h['VARIANCE'],h['ZODI'],fits.BinTableHDU(e[k],header=h['EPSF'].header,name='EPSF'),h['WCS-WAVE']]).writeto(fn+'.tmp',overwrite=True);os.replace(fn+'.tmp',fn);return 'ok'
        except Exception as ex:err=ex;time.sleep(3)
    return 'FAIL '+path+repr(err)[:100]
rows=sorted(csv.DictReader(open('frames.csv')),key=lambda r:float(r['em_min']))
t=time.time()
with ThreadPoolExecutor(8) as p:
    for i,r in enumerate(p.map(f,[r['uri'] for r in rows])):
        if r[:4]=='FAIL' or i%40==0:print(i,r,round(time.time()-t),flush=True)
print('done')
