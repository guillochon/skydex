import warnings,json,csv;warnings.filterwarnings('ignore')
import numpy as np
from astropy.io import fits;from astropy.wcs import WCS;from scipy.optimize import least_squares;from scipy.ndimage import maximum_filter
RA,DE=359.739042,18.215512;c=np.cos(np.radians(DE))
mad=lambda v:1.4826*np.nanmedian(abs(v-np.nanmedian(v)))
def L(f):
    h=fits.open(f)[0];d=h.header;return dict(d=np.squeeze(h.data).astype(np.float32),w=WCS(d).celestial,px=abs(d['CDELT2'])*3600,b=(d['BMAJ']*3600,d['BMIN']*3600,d['BPA']),date=d['DATE-OBS'],f=d.get('CRVAL3',0)/1e9,hd=d)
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
    s,x,y=q;m=np.hypot(x,y)<4;b=im['b'];k=np.argmax(np.where(np.hypot(x,y)<2.5,s,-9))
    p=least_squares(lambda p:(G(x,y,p[0],p[1],p[2],*(p[3:] if free else b))-s)[m],[s.flat[k],x.flat[k],y.flat[k]]+(list(b) if free else [])).x
    return dict(A=p[0],x=p[1],y=p[2],I=p[0]*(abs(p[3]*p[4])/b[0]/b[1] if free else 1))
if __name__=='__main__':
    rg=np.random.default_rng(1);off=[(a,b) for a,b in rg.uniform(-700,700,(1500,2)) if np.hypot(a,b)>20]
    ims={k+e:L(f'vl/{k}{e}_tt0.fits') for k in('ql','se') for e in('1.2','2.2','3.2')}
    d=np.nan_to_num(ims['se3.2']['d'],nan=-1);pk=(maximum_filter(d,41)==d)&(d>1.0e-3);ys,xs=np.where(pk);C=[(float(a),float(b)) for a,b in zip(*ims['se3.2']['w'].all_pix2world(xs,ys,0)) if np.hypot((a-RA)*c,b-DE)*3600>15]
    print('field',len(C));out={}
    ref=[fit(ims['se3.2'],*q,True) for q in C];iso=[r is not None and .85<r['I']/r['A']<1.25 for r in ref]
    for k,im in ims.items():
        n=np.array([forced(im,RA+a/3600/c,DE+b/3600) for a,b in off]);f=fit(im,RA,DE);fr=fit(im,RA,DE,True);sd=mad(n);o=dict(date=im['date'],beam=np.round(im['b'],2).tolist(),freq=im['f'],forced=forced(im,RA,DE),sd=sd,fit=f,I=fr['I'])
        g=[(fit(im,*q)['A'],r['A'],fit(im,*q,True)['I']) for q,r,i in zip(C,ref,iso) if i and r['A']>1.5 and fit(im,*q)];r=np.array([a/b for a,b,_ in g]);w=np.array([b for a,b,_ in g]);o['scale']=(float(np.median(r)),float(mad(r)),len(r));o['scale_bright']=(float(np.median(r[w>4])),float(mad(r[w>4])),int((w>4).sum()))
        out[k]=o;print(k,{a:(np.round(b,3).tolist() if isinstance(b,(float,np.floating,tuple)) else {x:round(float(y),3) for x,y in b.items()} if isinstance(b,dict) else b) for a,b in o.items()})
        if k[:2]=='se':
            t=L(f'vl/{k}_tt1.fits');s1=mad(np.array([forced(t,RA+a/3600/c,DE+b/3600) for a,b in off[:800]]));p=(RA+f['x']/3600/c,DE+f['y']/3600)
            if f['A']>1:
                a0=forced(t,*p)/forced(im,*p);o['alpha']=(a0,s1/f['A']);print('   ALPHA %.2f +- %.2f (tt1 noise)'%o['alpha'])
            K=[]
            for q,i in zip(C,iso):
                v=fit(im,*q)
                if not i or not v or v['A']<2:continue
                u=(q[0]+v['x']/3600/c,q[1]+v['y']/3600);K.append((round(v['A'],1),round(float(forced(t,*u)/forced(im,*u)),2),round(float(s1/v['A']),2)))
            K.sort(reverse=True);al=np.array([x[1] for x in K]);o['actl']=K;print('   controls n%d median %.2f mad %.2f'%(len(K),np.median(al),mad(al)),K[:60])
    json.dump(out,open('raw/vl.json','w'),default=float);json.dump([(q,r['A']) for q,r,i in zip(C,ref,iso) if i],open('raw/vl_field.json','w'))
