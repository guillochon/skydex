# Independent PSF photometry on public ZTF difference images at the DR10 host position
import csv,io,os,sys,time,requests,numpy as np,concurrent.futures as cf
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift
RA,DEC=168.66904246,-24.86673610
rows={}
for r in csv.DictReader(open('data/arch_ztf_meta.txt')): rows[(r['filefracday'],r['filtercode'],r['field'],r['ccdid'],r['qid'])]=r
rows=[r for r in rows.values() if 2459000<float(r['obsjd'])<2460000]
B='https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/'
def get(u,fn):
    if os.path.exists(fn): return open(fn,'rb').read()
    err=""
    for k in range(12):
        try:
            r=requests.get(u,timeout=40)
            if r.status_code==200: open(fn,'wb').write(r.content); return r.content
            if r.status_code==404: return None
            err=str(r.status_code); time.sleep(3+3*k)
        except Exception as e: err=repr(e)[:200]
    raise IOError(f"failed {err}")
os.makedirs('data/ztf',exist_ok=True)
def one(r):
    f=r['filefracday']; stem=f"ztf_{f}_{int(r['field']):06d}_{r['filtercode']}_c{int(r['ccdid']):02d}_o_q{r['qid']}"
    base=f"{B}{f[:4]}/{f[4:8]}/{f[8:]}/{stem}"
    out=dict(mjd=float(r['obsjd'])-2400000.5,band=r['filtercode'],seeing=r['seeing'],maglimit=r['maglimit'],infobits=r['infobits'],stem=stem)
    try:
        d=get(base+f'_scimrefdiffimg.fits.fz?center={RA},{DEC}&size=100arcsec&gzip=false',f'data/ztf/{stem}_d.fits')
        p=get(base+'_diffimgpsf.fits',f'data/ztf/{stem}_p.fits')
        if d is None or p is None: out['status']='no difference image'; return out
        h=[x for x in fits.open(io.BytesIO(d)) if x.data is not None and x.data.ndim==2][0]
        P=fits.open(io.BytesIO(p))[0].data.astype(float); D=h.data.astype(float); H=h.header
        x,y=WCS(H).all_world2pix(RA,DEC,0); ix,iy=int(round(float(x))),int(round(float(y))); n=P.shape[0]//2
        def fit(ix,iy,dx,dy):
            S=shift(P,(dy,dx),order=3); S/=S.sum(); c=slice(n-5,n+6); S=S[c,c]
            A=D[iy-5:iy+6,ix-5:ix+6]
            if A.shape!=S.shape or not np.isfinite(A).all(): return np.nan
            M=np.c_[S.ravel(),np.ones(S.size)]; return np.linalg.lstsq(M,A.ravel(),rcond=None)[0][0]
        fl=fit(ix,iy,float(x)-ix,float(y)-iy)
        g=[fit(int(a),int(b),0,0) for a in range(12,D.shape[1]-12,9) for b in range(12,D.shape[0]-12,9) if np.hypot(a-ix,b-iy)>14]
        g=np.array(g); g=g[np.isfinite(g)]; s=1.4826*np.median(abs(g-np.median(g)))
        k=10**(-0.4*(H['MAGZP']-23.9)); out.update(flux=fl*k,err=s*k,zp=H['MAGZP'],n_empty=len(g),status='ok' if np.isfinite(fl) else 'masked')
    except Exception as e: out['status']='ERROR '+repr(e)[:300]
    return out
with cf.ThreadPoolExecutor(2) as ex: R=list(ex.map(one,sorted(rows,key=lambda r:float(r['obsjd']))))
K=['mjd','band','flux','err','zp','seeing','maglimit','infobits','n_empty','status','stem']
w=csv.DictWriter(open('data/ztf_diff.csv','w',newline=''),K); w.writeheader(); w.writerows(R)
import collections; print(collections.Counter(r['status'] for r in R))
