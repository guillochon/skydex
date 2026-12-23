import sys,os,json,glob,warnings;warnings.filterwarnings('ignore')
import numpy as np
from astropy.io import fits;from astropy.wcs import WCS;from scipy.optimize import least_squares;from scipy.ndimage import maximum_filter
from targets import T
def L(f):
    h=[x for x in fits.open(f) if x.data is not None][0];d=h.header
    return dict(d=np.squeeze(h.data).astype(np.float32),w=WCS(d).celestial,px=abs(d['CDELT2'])*3600,b=(d['BMAJ']*3600,d['BMIN']*3600,d['BPA']),date=d.get('DATE-OBS'),f=d.get('CRVAL3'))
def tm(im,ra,de,R=7):
    x,y=[float(q) for q in im['w'].all_world2pix(ra,de,0)];ix,iy=round(x),round(y);r=int(R/im['px'])
    if min(ix,iy)<r:return None
    s=im['d'][iy-r:iy+r+1,ix-r:ix+r+1]
    if s.shape!=(2*r+1,)*2 or not np.isfinite(s).all():return None
    yy,xx=np.mgrid[-r:r+1,-r:r+1];return s.astype(float)*1e3,-(xx-(x-ix))*im['px'],(yy-(y-iy))*im['px']
def G(dx,dy,A,x0,y0,M,m,pa):
    p=np.radians(pa);u=(dx-x0)*np.sin(p)+(dy-y0)*np.cos(p);v=(dx-x0)*np.cos(p)-(dy-y0)*np.sin(p);return A*np.exp(-4*np.log(2)*((u/M)**2+(v/m)**2))
def forced(im,ra,de,R=2.5):
    q=tm(im,ra,de)
    if q is None:return np.nan
    s,x,y=q;m=np.hypot(x,y)<R;g=G(x,y,1,0,0,*im['b'])[m];return g@s[m]/(g@g)
def fit(im,ra,de,free=False):
    q=tm(im,ra,de)
    if q is None:return None
    s,x,y=q;m=np.hypot(x,y)<5;b=im['b']
    p=least_squares(lambda p:(G(x,y,p[0],p[1],p[2],*(p[3:] if free else b))-s)[m],[s[np.hypot(x,y)<2].max(),0,0]+(list(b) if free else [])).x
    return dict(A=p[0],x=p[1],y=p[2],IA=abs(p[3]*p[4])/b[0]/b[1] if free else 1)
def run(n):
    P=T[n];c=np.cos(np.radians(P[1]));out=dict(ep=[],ctl=[]);rg=np.random.default_rng(1)
    off=[(a,b) for a,b in rg.uniform(-420,420,(900,2)) if np.hypot(a,b)>20]
    mad=lambda v:1.4826*np.nanmedian(abs(v-np.nanmedian(v)))
    ims={}
    for f in sorted(glob.glob(f'raw/vl/{n}_*_tt0.fits')):
        _,e,k,_=os.path.basename(f).split('_');ims[k,e]=(L(f),f)
    # field sources: union of peaks over QL images
    C=[]
    for (k,e),(im,f) in ims.items():
        if k!='ql':continue
        d=np.where(np.isfinite(im['d']),im['d'],-1);pk=(maximum_filter(d,31)==d)&(d>2.0e-3);ys,xs=np.where(pk)
        for a,b in zip(*im['w'].all_pix2world(xs,ys,0)):
            if all(np.hypot((a-q[0])*c,b-q[1])*3600>4 for q in C) and np.hypot((a-P[0])*c,b-P[1])*3600>15:C.append((float(a),float(b)))
    F={}
    for (k,e),(im,f) in ims.items():
        nn=np.array([forced(im,P[0]+a/3600/c,P[1]+b/3600) for a,b in off]);sd=mad(nn);r=dict(ep=e,kind=k,date=str(im['date'])[:10],freq=im['f'],beam=im['b'],n_blank=int(np.isfinite(nn).sum()),forced=float(forced(im,*P)),blank_med=float(np.nanmedian(nn)),sd=float(sd),fit=fit(im,*P),free=fit(im,*P,True),nabove=float(np.nanmean(nn>forced(im,*P))))
        F[k,e]=[fit(im,*q,True) for q in C]
        t=f.replace('tt0','tt1')
        if os.path.exists(t):
            t1=L(t);s1=mad(np.array([forced(t1,P[0]+a/3600/c,P[1]+b/3600) for a,b in off[:500]]));fr=fit(im,*P);p=(P[0]+fr['x']/3600/c,P[1]+fr['y']/3600)
            r['alpha']=float(forced(t1,*p)/forced(im,*p));r['ealpha']=float(s1/forced(im,*p));K=[]
            for q in C:
                v=fit(im,*q)
                if not v or v['A']<1.5:continue
                u=(q[0]+v['x']/3600/c,q[1]+v['y']/3600);w=fit(im,*u,True)
                if w['IA']<1.3:K.append((*u,v['A'],w['IA'],float(forced(t1,*u)/forced(im,*u)),float(s1/v['A'])))
            r['actl']=K
        out['ep'].append(r)
    ks=[e for k,e in ims if k=='ql'];ref='3.1' if '3.1' in ks else '3.2'
    for e in ks+['se'+e for k,e in ims if k=='se']:
        kk=('se',e[2:]) if e[:2]=='se' else ('ql',e);g=[(b['A']/a['A'],C[i],a['A'],a['IA']) for i,(a,b) in enumerate(zip(F['ql',ref],F[kk])) if a and b and a['A']>2.5 and 0.8<a['IA']<1.4 and 0<b['A']]
        r=np.array([x[0] for x in g]);out['ctl'].append((kk,len(r),float(np.median(r)),float(mad(r)),sorted(np.round(r,2).tolist())))
    json.dump(out,open(f'raw/vl_{n}.json','w'),default=float);return out,n
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as ex:
        for o,n in ex.map(run,[a for a in sys.argv[1:]] or list(T)):
            print('==',n)
            for r in sorted(o['ep'],key=lambda r:r['date']):
                print(r['kind'],r['ep'],r['date'],'F %.2f±%.2f'%(r['forced'],r['sd']),'fitA %.2f off %.2f,%.2f I/A %.2f'%(r['fit']['A'],r['fit']['x'],r['fit']['y'],r['free']['IA']),'blank>F %.3f'%r['nabove'],'alpha %.2f±%.2f'%(r['alpha'],r['ealpha']) if 'alpha' in r else '',flush=True)
                if 'actl' in r:
                    K=np.array(r['actl']);b=K[K[:,2]>2.5] if len(K) else K;print('    ctl alphas(A,al,e)',[(round(k[2],1),round(k[4],2),round(k[5],2)) for k in b])
            for q in o['ctl']:print('  scale',*q)
