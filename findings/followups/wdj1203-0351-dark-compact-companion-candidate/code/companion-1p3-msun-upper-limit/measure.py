"""PSF positions of Gaia stars on each image: common elliptical Moffat from bright isolated stars, then fixed-shape fits."""
import sys,glob,os,warnings,numpy as np,pandas as pd;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS;from scipy.optimize import least_squares
from scipy.spatial import cKDTree;from concurrent.futures import ProcessPoolExecutor
RA,DE=180.863068,-3.864037;RAD=9.;TID=3600784101453881088
g=pd.read_csv('field.csv')
def run(f):
    h=fits.open(f);out=[];info=[];nm=os.path.basename(f)[:-5];best=None
    for e in h:
        if e.data is None or e.data.ndim!=2:continue
        w=WCS(e.header);ny,nx=e.data.shape;xy=w.all_world2pix([[RA,DE]],0,quiet=True)[0]
        if 0<xy[0]<nx and 0<xy[1]<ny:best=(e,w,xy);break
    if best is None:return nm,'target off image'
    e,w,xy=best;im=np.asarray(e.data,float);H0=h[0].header;H=e.header;get=lambda k:H.get(k) if H.get(k) is not None else H0.get(k)
    mjd=get('MJD-OBS');end=get('MJD-END');ex=get('EXPTIME') or 0;mid=(mjd+end)/2 if end and 0<end-mjd<.1 else mjd+ex/2/86400
    t=2000+(mid-51544.5)/365.25;sc=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600
    d=t-2017.5;ra=g.ra+g.pmra.fillna(0)*d/3.6e6/np.cos(np.radians(g.dec));de=g.dec+g.pmdec.fillna(0)*d/3.6e6
    P=w.all_world2pix(np.column_stack([ra,de]),0,quiet=True);sep=np.hypot((ra-RA)*.9977,de-DE)*60;ok=(P[:,0]>15)&(P[:,0]<nx-16)&(P[:,1]>15)&(P[:,1]<ny-16)&(sep<RAD).values&(g.phot_g_mean_mag<20.6).values;G=g[ok].reset_index(drop=True);P=P[ok]
    def cen(x,y,k):
        a,b=int(round(x)),int(round(y));s=im[max(b-k,0):b+k+1,max(a-k,0):a+k+1]
        if s.shape!=(2*k+1,2*k+1) or not np.isfinite(s).all():return None
        j=np.unravel_index(s.argmax(),s.shape);return a-k+j[1]-x,b-k+j[0]-y
    br=np.flatnonzero(G.phot_g_mean_mag.between(16,19));sh=[cen(*P[i],int(2.2/sc)) for i in br];sh=np.array([s for s in sh if s]);P=P+np.median(sh,0)
    fw=1./sc;R=int(np.ceil(1.8/sc));yy,xx=np.mgrid[-R:R+1,-R:R+1];T=cKDTree(P);dn=T.query(P,2)[0][:,1]*sc
    def psf(v,X,Y,x0,y0):
        a,b,c,be=np.exp(v[0]),np.exp(v[1]),v[2]*np.exp((v[0]+v[1])/2),v[3];dx,dy=X-x0,Y-y0;return (1+a*dx*dx+b*dy*dy+2*c*dx*dy)**-be
    def fit(i,shape=None):
        a,b=np.round(P[i]).astype(int);D=im[b-R:b+R+1,a-R:a+R+1]
        if D.shape!=(2*R+1,)*2 or not np.isfinite(D).all():return None
        X,Y=xx+a,yy+b;m=np.hypot(X-P[i,0],Y-P[i,1])<=R;X,Y,D=X[m],Y[m],D[m]
        nb=[j for j in T.query_ball_point(P[i],R+1.5/sc) if j!=i]
        def mod(v):
            sp=v[2:6] if shape is None else shape;A=np.column_stack([psf(sp,X,Y,P[i,0]+v[0],P[i,1]+v[1])]+[psf(sp,X,Y,P[j,0]+v[0],P[j,1]+v[1]) for j in nb]+[np.ones(len(X))]);c=np.linalg.lstsq(A,D,rcond=None)[0];return A@c-D,c
        s0=np.log((2**(1/3.)-1)*4/fw**2);v0=np.r_[0,0] if shape is not None else np.r_[0,0,s0,s0,0,3.]
        q=least_squares(lambda v:mod(v)[0],v0,method='lm',max_nfev=200);r,c=mod(q.x);s2=(r@r)/max(1,len(r)-len(v0)-len(nb)-2);C=np.linalg.pinv(q.jac.T@q.jac)*s2
        return q.x,c[0],np.sqrt(np.diag(C))[:2],D.max()
    S=[]
    iso=np.flatnonzero(G.phot_g_mean_mag.between(15.8,18.8)&(dn>5));iso=iso[np.argsort(np.hypot(*(P[iso]-xy).T))][:45]
    for i in iso:
        z=fit(i)
        if z and z[1]>0 and 1.2<z[0][5]<12:S.append(z[0][2:6])
    S=np.median(S,0);F=2*np.sqrt((2**(1/S[3])-1)/np.exp((S[0]+S[1])/2))*sc
    for i in range(len(P)):
        z=fit(i,S)
        if z is None or z[1]<=0 or np.hypot(*z[0][:2])*sc>.7:continue
        X=P[i]+z[0][:2];r=w.all_pix2world([X],0)[0];out.append((nm,t,G.source_id[i],r[0],r[1],z[2][0]*sc*1e3,z[2][1]*sc*1e3,z[1],z[3],X[0],X[1]))
    pd.DataFrame(out,columns='img t source_id ra dec ex ey flux peak px py'.split()).to_csv(f'meas/{nm}.csv',index=False);o=[x for x in out if x[2]==TID]
    return nm,round(t,3),'fwhm',round(F,2),'beta',round(S[3],1),'n',len(out),'target err',o and (round(o[0][5],1),round(o[0][6],1))
def safe(f):
    try:return run(f)
    except Exception as e:return f,repr(e)[:150]
if __name__=='__main__':
    os.makedirs('meas',exist_ok=True);F=sys.argv[1:] or [f for f in sorted(glob.glob('cut/*.fits')) if 'test' not in f and not os.path.exists('meas/'+os.path.basename(f)[:-5]+'.csv')]
    with ProcessPoolExecutor(3) as p:
        for z in p.map(safe,F):print(*z,flush=True)
