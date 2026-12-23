import glob,numpy as np,warnings,json;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS;from scipy.optimize import least_squares;from scipy.ndimage import maximum_filter
P=(16.959277,27.314787)
def L(e,k,t):
    g=[f for f in glob.glob(f'raw/vl/VLASS{e}.{k}*{t}.subim.fits')]
    if not g:return None
    h=fits.open(g[0]);h=[x for x in h if x.data is not None][0];hd=h.header
    return dict(d=np.squeeze(h.data).astype(float),w=WCS(hd).celestial,px=abs(hd['CDELT2'])*3600,b=(hd.get('BMAJ',0)*3600,hd.get('BMIN',0)*3600,hd.get('BPA',0)),date=hd.get('DATE-OBS'),f=hd.get('CRVAL3'))
def tmpl(im,ra,de,R=6):
    x,y=[float(q) for q in im['w'].all_world2pix(ra,de,0)];ix,iy=round(x),round(y);r=int(R/im['px'])
    s=im['d'][iy-r:iy+r+1,ix-r:ix+r+1]
    if s.shape!=(2*r+1,)*2 or not np.isfinite(s).all():return None
    yy,xx=np.mgrid[-r:r+1,-r:r+1];return s,-(xx-(x-ix))*im['px'],(yy-(y-iy))*im['px']
def G(dx,dy,A,x0,y0,M,m,pa):
    p=np.radians(pa);u=(dx-x0)*np.sin(p)+(dy-y0)*np.cos(p);v=(dx-x0)*np.cos(p)-(dy-y0)*np.sin(p);return A*np.exp(-4*np.log(2)*((u/M)**2+(v/m)**2))
def forced(im,ra,de,R=2.5):
    q=tmpl(im,ra,de)
    if q is None:return np.nan
    s,dx,dy=q;m=np.hypot(dx,dy)<R;g=G(dx,dy,1,0,0,*im['b'])[m];return (g@s[m])/(g@g)*1e3
def fit(im,ra,de,free=False):
    q=tmpl(im,ra,de)
    if q is None:return None
    s,dx,dy=q;s=s*1e3;m=np.hypot(dx,dy)<5;b=im['b']
    r=least_squares(lambda p:(G(dx,dy,p[0],p[1],p[2],*(p[3:] if free else b))-s)[m],[s[m].max(),0,0]+(list(b) if free else []));p=r.x
    return dict(A=p[0],x=p[1],y=p[2],I=p[0]*abs(p[3]*p[4])/b[0]/b[1] if free else p[0])
if __name__=='__main__':
    rg=np.random.default_rng(1);off=[(a,b) for a,b in rg.uniform(-300,300,(700,2)) if np.hypot(a,b)>20]
    ref=L('3.2','se','tt0');d=ref['d'];ok=np.isfinite(d);pk=(maximum_filter(np.where(ok,d,-1),25)==d)&(d>1.5e-3);ys,xs=np.where(pk);ra,de=ref['w'].all_pix2world(xs,ys,0);C=[(a,b) for a,b in zip(ra,de) if np.hypot((a-P[0])*.888,b-P[1])*3600>10]
    out={}
    for k in('se','ql'):
        for e in('1.2','2.2','3.2'):
            im=L(e,k,'tt0')
            if im is None:print(e,k,'missing');continue
            n=np.array([forced(im,P[0]+a/3600/.8885,P[1]+b/3600) for a,b in off]);n=n[np.isfinite(n)];sd=1.4826*np.median(abs(n-np.median(n)));f=forced(im,*P)
            print(e,k,im['date'],im['f'],'beam',np.round(im['b'],2),'forced %.3f +- %.3f'%(f,sd),'fit',{a:round(b,3) for a,b in fit(im,*P).items()},{a:round(b,3) for a,b in fit(im,*P,True).items()});out[k+e]=[fit(im,a,b) for a,b in C]
            t1=L(e,k,'tt1')
            if t1 is not None and f>1:
                n1=np.array([forced(t1,P[0]+a/3600/.8885,P[1]+b/3600) for a,b in off]);s1=1.4826*np.nanmedian(abs(n1-np.nanmedian(n1)))
                fr=fit(im,*P);p=(P[0]+fr['x']/3600/.8885,P[1]+fr['y']/3600);a=forced(t1,*p)/forced(im,*p);print('  tt1 alpha %.2f +- %.2f'%(a,s1/f),'s1 %.3f'%s1)
                for a,b in C:
                    c=fit(im,a,b);
                    if c is None or c['A']<2:continue
                    q=(a+c['x']/3600/.8885,b+c['y']/3600);fI=fit(im,a,b,True)
                    print('   ctl %.4f %.4f r %.1f A %.2f I/A %.2f alpha %.2f +- %.2f'%(*q,np.hypot((a-P[0])*.8885,b-P[1])*60,c['A'],fI['I']/c['A'],forced(t1,*q)/forced(im,*q),s1/c['A']))
    for k in('se','ql'):
        for e in('1.2','2.2'):
            if k+e in out and k+'3.2' in out:
                r=np.array([a['A']/b['A'] for a,b in zip(out[k+'3.2'],out[k+e]) if a and b and a['A']>3 and b['A']>1.5]);print('scale 3.2/'+e,k,len(r),np.round(np.percentile(r,[16,50,84]),3))
