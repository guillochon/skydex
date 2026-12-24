"""Fetch the DECam CCDs covering the source from the NOIRLab archive cutout service (public data)."""
import json,os,requests,time
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
RA,DEC=168.66905360,-24.86670824
x=[a for a in json.load(open('data/noirlab_sia.json')) if a.get('proc_type')=='instcal' and a.get('prod_type')=='image']
f=[a for a in x if a['file_dateobs'][:4]in('2018','2021','2022','2023') or a['filter'][0] in 'i' or a['file_dateobs'][:7]=='2020-02']
f=[a for a in f if '_ls9' not in a['archive_filename']]
os.makedirs('data/decam',exist_ok=True)
def g(a):
    h=int(a['hdu_idx'])+1; fn=f"data/decam/{os.path.basename(a['archive_filename'])[:-8]}_{h}.fits"
    if not os.path.exists(fn):
        for k in range(4):
            try:
                r=requests.get(a['url'].split('?')[0]+f'?hdus=0,{h}',timeout=300)
                if r.ok and r.content[:6]==b'SIMPLE': open(fn,'wb').write(r.content); break
                e=(r.status_code,r.text[:80])
            except Exception as ex: e=repr(ex)[:90]
            time.sleep(4)
        else: return fn,'FAIL',e
    try:
        H=fits.open(fn); h1=[q for q in H if q.data is not None][0]; w=WCS(h1.header); px=w.all_world2pix([[RA,DEC]],0)[0]
        p=H[0].header
        return fn,os.path.getsize(fn)//1000,h1.shape,[round(float(v)) for v in px],p.get('MJD-OBS'),p.get('EXPTIME'),p.get('MAGZERO',h1.header.get('MAGZERO')),h1.header.get('FWHM',p.get('FWHM'))
    except Exception as ex: return fn,'ERR',repr(ex)[:100]
with ThreadPoolExecutor(3) as ex:
    for r in ex.map(g,f): print(*r,flush=True)
