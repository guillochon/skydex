import requests,sys,os,csv,numpy as np,warnings,io,re,time;warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor as X
from astropy.io import fits;from astropy.wcs import WCS
from targets import T
H='https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/p1bm_frm/';S=requests.Session();S.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=32))
def get(u,a,b):
    for k in range(4):
        try:
            r=S.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=30)
            if r.status_code in(200,206):return r.content
            if r.status_code==404:return None
        except Exception:pass
        time.sleep(.5)
def f(a):
    n,l=a;s,fr,b=l['scan_id'],int(l['frame_num']),l['band'];o=f'wcut/{n}_{s}_{fr:03d}_{b}.npz'
    if os.path.exists(o):return 1
    u=f'{H}{s[-2:]}/{s}/{fr:03d}/{s}{fr:03d}-w{b}-int-1b.fits';c=get(u,0,57599)
    if c is None or c[:6]!=b'SIMPLE':return 0
    e=re.search(rb'END {77}',c)
    if not e:return 0
    hs=-(-e.end()//2880)*2880;h=fits.Header.fromstring(c[:hs].decode('ascii','ignore'));w=WCS(h);x,y=[float(q) for q in w.all_world2pix(*T[n],0)];nx,ny=h['NAXIS1'],h['NAXIS2'];R=80
    y0,y1=max(0,int(y)-R),min(ny,int(y)+R+1);x0,x1=max(0,int(x)-R),min(nx,int(x)+R+1)
    if not(10<x<nx-10 and 10<y<ny-10):return 0
    d=get(u,hs+y0*nx*4,hs+y1*nx*4-1);d=np.frombuffer(d,'>f4').reshape(y1-y0,nx)[:,x0:x1].astype(np.float32)
    np.savez_compressed(o,d=d,x0=x0,y0=y0,h=h.tostring(),mjd=float(l['mjd_obs']));return 1
if __name__=='__main__':
    for n in sys.argv[1:]:
        L=[(n,l) for l in csv.DictReader(open(f'wcut/{n}.csv'))]
        t=time.time()
        with X(16) as p:print(n,len(L),'ok',sum(p.map(f,L)),round(time.time()-t),flush=True)
