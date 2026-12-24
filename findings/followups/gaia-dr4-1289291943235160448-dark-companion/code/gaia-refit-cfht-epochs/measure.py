"""Positions of every Gaia star on each image: elliptical Moffat with the image's common shape, neighbours fitted together."""
import sys,glob,os,warnings,numpy as np,pandas as pd;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS;from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
RA,DE=223.523783,32.578277
g=pd.read_csv('field_stars.csv',usecols=['source_id','ra','dec','pmra','pmdec','parallax','phot_g_mean_mag','bp_rp','ruwe']).apply(pd.to_numeric,errors='coerce')
g['source_id']=pd.read_csv('field_stars.csv',usecols=['source_id']).source_id
def FW(im,P,G):
    o=[]
    for (a,b),m in zip(P,G):
        if not 17.3<m<19:continue
        a,b=int(round(a)),int(round(b));s=im[b-12:b+13,a-12:a+13]
        if s.shape!=(25,25) or not np.isfinite(s).all():continue
        k=np.median(np.r_[s[0],s[-1],s[:,0],s[:,-1]]);o.append(2*np.sqrt(((s-k)>(s.max()-k)/2).sum()/np.pi))
    return float(np.median(o))
def psf(p,x,y,x0,y0):
    a,b,c,be=p;dx,dy=x-x0,y-y0;return (1+a*dx*dx+b*dy*dy+2*c*dx*dy)**-be
def run(f):
    try:
        h=fits.open(f);out=[]
        for e in h:
            if e.data is None or e.data.ndim!=2:continue
            w=WCS(e.header);im=np.asarray(e.data,float);ny,nx=im.shape;xy=w.all_world2pix([[RA,DE]],0,quiet=True)[0]
            if not(0<xy[0]<nx and 0<xy[1]<ny):continue
            p0=h[0].header;mjd=(e.header.get('MJD-OBS') or p0.get('MJD-OBS'))+ (p0.get('EXPTIME') or e.header.get('EXPTIME') or 0)/172800;fl=str(p0.get('FILTER') or p0.get('HIERARCH ESO INS FILT1 NAME'));ex=p0.get('EXPTIME') or 0
            t=2000+(mjd-51544.5)/365.25;scale=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600
            ra=g.ra+g.pmra.fillna(0)*(t-2017.5)/3.6e6/np.cos(np.radians(g.dec));de=g.dec+g.pmdec.fillna(0)*(t-2017.5)/3.6e6
            P=w.all_world2pix(np.column_stack([ra,de]),0,quiet=True);ok=(P[:,0]>12)&(P[:,0]<nx-13)&(P[:,1]>12)&(P[:,1]<ny-13);G=g[ok].reset_index(drop=True);P=P[ok]
            fw=FW(im,P,g[ok].phot_g_mean_mag.values)
            r=int(np.ceil(max(1.25*fw,3)));T=cKDTree(P);yy,xx=np.mgrid[-r-9:r+10,-r-9:r+10]
            med=np.median(im);
            # global shift from bright stars' centroids
            br=np.flatnonzero(G.phot_g_mean_mag.between(17,19));sh=[]
            for i in br:
                a,b=np.round(P[i]).astype(int);k=int(max(8,2*fw));s=im[max(b-k,0):b+k+1,max(a-k,0):a+k+1]
                if s.shape!=(2*k+1,2*k+1):continue
                j=np.unravel_index(s.argmax(),s.shape);sh.append((a-k+j[1]-P[i,0],b-k+j[0]-P[i,1]))
            sh=np.median(sh,0);P=P+sh
            def group(i,shape=None,free=False):
                """fit star i with neighbours; returns params"""
                x0,y0=P[i];ax,ay=int(round(x0)),int(round(y0));R=r
                if ax-R<0 or ay-R<0 or ax+R>=nx or ay+R>=ny:return None
                Y,X=np.mgrid[ay-R:ay+R+1,ax-R:ax+R+1];D=im[ay-R:ay+R+1,ax-R:ax+R+1];m=np.hypot(X-x0,Y-y0)<=R+.3;X,Y,D=X[m],Y[m],D[m]
                nb=[j for j in T.query_ball_point(P[i]-sh,R+1.6*fw) if j!=i and G.phot_g_mean_mag[j]<G.phot_g_mean_mag[i]+3.2];nb=sorted(nb,key=lambda j:np.hypot(*(P[j]-P[i])))[:6];J=[i]+nb
                if not np.isfinite(D).all():return None
                def lin(sp,pos):
                    A=np.column_stack([psf(sp,X,Y,*q) for q in pos]+[np.ones(len(X))]);c=np.linalg.lstsq(A,D,rcond=None)[0];return A@c-D,c
                nn=len(J);near=[k for k in range(nn) if k==0 or np.hypot(*(P[J[k]]-P[i]))<R]
                def fun(v):
                    sp=(np.exp(v[-4]),np.exp(v[-3]),v[-2]*np.exp((v[-4]+v[-3])/2),v[-1]) if free else shape
                    pos=[P[j].copy() for j in J]
                    pos[0]=P[i]+v[:2]
                    for q in range(1,nn):pos[q]=P[J[q]]+v[:2]           # neighbours keep their Gaia offset from the star
                    return lin(sp,pos)
                v0=np.r_[0,0];
                if free:s0=(2**(1/3.)-1)*4/fw**2;v0=np.r_[v0,np.log(s0),np.log(s0),0,3.]
                q=least_squares(lambda v:fun(v)[0],v0,loss='linear',method='lm' ,max_nfev=80 if free else 30);rs,c=fun(q.x);J_=q.jac;dof=max(1,len(rs)-len(v0)-nn-1);s2=(rs**2).sum()/dof
                C=np.linalg.pinv(J_.T@J_)*s2;return q.x,c,np.sqrt(np.diag(C)),np.sqrt(s2),im[ay-1:ay+2,ax-1:ax+2].max()
            d,_=T.query(P-sh,2);iso=np.flatnonzero(G.phot_g_mean_mag.between(17.2,19.6)&(d[:,1]>2.2*fw));o=np.argsort(np.hypot(*(P[iso]-xy).T));sp=[]
            for i in iso[o[:120]]:
                try:
                    z=group(i,free=True)
                    if z and z[0][-1]<12 and z[0][-1]>1.2:sp.append((z[0][-4],z[0][-3],z[0][-2],z[0][-1],z[1][0]))
                except Exception:pass
            sp=np.array(sp);m=np.median(sp[:,:4],0)
            m=np.r_[m[:3],np.median(sp[:,3])];S=(np.exp(m[0]),np.exp(m[1]),m[2]*np.exp((m[0]+m[1])/2),m[3])
            sky=1.48*np.median(abs(im-med))
            for i in range(len(P)):
                if np.hypot((G.ra[i]-RA)*.8427,G.dec[i]-DE)*60>12 or not(15.5<G.phot_g_mean_mag[i]<20.3):continue
                try:z=group(i,S)
                except Exception:z=None
                if z is None or z[1][0]<=0 or np.hypot(*z[0])>1.2*fw:continue
                X=P[i]+z[0];rd=w.all_pix2world([X],0)[0];out.append((os.path.basename(f)[:-5],t,mjd,fl,ex,fw*scale,G.source_id[i],rd[0],rd[1],z[2][0]*scale*1e3,z[2][1]*scale*1e3,z[1][0],z[3],z[4],X[0],X[1]))
        pd.DataFrame(out,columns='img t mjd filt exp fwhm source_id ra dec ex ey flux rms peak px py'.split()).to_csv('meas/'+os.path.basename(f)[:-5]+'.csv',index=False);return f[4:],len(out),fl,round(t,2),'fwhm',round(fw*scale,2),'beta',round(S[3],2),'nshape',len(sp)
    except Exception as e:
        import traceback;return f,traceback.format_exc()[-300:]
if __name__=='__main__':
    os.makedirs('meas',exist_ok=True)
    F=sys.argv[1:] or [f for f in sorted(glob.glob('cut/*.fits')) if '_ood_' not in f];F=[f for f in F if not os.path.exists('meas/'+os.path.basename(f)[:-5]+'.csv')]
    with ProcessPoolExecutor(3) as p:
        for z in p.map(run,F):print(*z,flush=True)
