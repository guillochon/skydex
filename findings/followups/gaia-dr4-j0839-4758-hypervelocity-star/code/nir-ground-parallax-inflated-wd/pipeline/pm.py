"""Ground-only astrometry: DECam (2018-19), VPHAS+ (2017), VVVX J/H (2018); local tie to Gaia stars; pm+parallax fit; field-star controls."""
from phot import *
import glob,json,os
from astropy.coordinates import get_sun,SkyCoord
from astropy.time import Time
def files():
    L={}
    for l in open('dec/list.txt'):
        m,h,b,t=l.split()
        if os.path.exists(f'dec/{m}.fits'):L[f'dec/{m}.fits']=('DEC-'+b,Time(t.replace('Z','')).mjd)
    for f in glob.glob('vvv/*.fits'):
        b,m=f.replace('\\','/').split('/')[-1].rsplit('_',2)[0:2]
        if b in('J','H','r_SDSS','i_SDSS','g_SDSS'):L[f]=('ESO-'+b,float(m))
    return L
def load2(f):
    h=fits.open(f);best=None
    for x in h[1:]:
        if x.data is not None and x.data.ndim==2:
            w=WCS(x.header);p=w.world_to_pixel_values(RA0,DE0);sh=x.data.shape
            if 20<p[0]<sh[1]-20 and 20<p[1]<sh[0]-20:
                X0=max(0,int(p[0])-1100);Y0=max(0,int(p[1])-1100);a=x.data[Y0:Y0+2200,X0:X0+2200].astype(float);w=w[Y0:Y0+2200,X0:X0+2200];best=(a,w)
    return best
def one(arg):
    import pickle
    c='cache_'+os.path.basename(arg[0])+'.pkl'
    if os.path.exists(c):return pickle.load(open(c,'rb'))
    r=one0(arg);pickle.dump(r,open(c,'wb'));return r
def one0(arg):
    f,(b,mjd)=arg;L=load2(f)
    if L is None:return (f,b,mjd,None)
    a,w=L;ep=2000+(mjd-51544.5)/365.25;a=np.nan_to_num(a,nan=np.nanmedian(a))
    # parallax not applied to reference stars (median 0.4 mas)
    ra,de=prop(ep);x,y=w.world_to_pixel_values(ra,de);tr=cKDTree(np.c_[x,y])
    sc=abs(np.linalg.det(w.pixel_scale_matrix))**.5*3600
    ok=(x>62)&(y>62)&(x<a.shape[1]-62)&(y<a.shape[0]-62);iso=np.zeros(len(x),bool)
    near=np.hypot((g['ra']-RA0)*cd,g['dec']-DE0)<0.05;ii=np.where(ok&near&(gm>15.5)&(gm<20.4))[0]
    C=np.full((len(x),2),np.nan);S=np.full(len(x),np.nan)
    fw=1.1/sc/2.355*1.1
    for i in ii:
        if len(tr.query_ball_point((x[i],y[i]),3/sc))>1 and g['id'][i]!=TID:continue
        bb,sg=bkg(a,x[i],y[i],5/sc,9/sc)
        C[i]=cen(a-bb,x[i],y[i],s=fw)
    d=C-np.c_[x,y];rf=np.isfinite(d[:,0])&(gm>15.8)&(gm<19.3)&(g['ruwe']<1.3)
    A=lambda k:np.c_[np.ones(k.sum()),*(lambda u,v:(u,v,u*u,u*v,v*v))((x[k]-x[g['id']==TID])/500,(y[k]-y[g['id']==TID])/500)]
    al=np.isfinite(d[:,0]);wgt=A(rf);kk=np.ones(rf.sum(),bool)
    for _ in range(8):
        c=np.linalg.lstsq(wgt[kk],d[rf][kk],rcond=None)[0];r=d[rf]-wgt@c;s=1.4826*np.median(abs(r[kk]),0);kk=(abs(r)<3.5*s).all(1)
    e=np.full((len(x),2),np.nan);e[al]=d[al]-A(al)@c
    # pixel->sky (E,N) mas
    J=w.pixel_scale_matrix*3.6e6; en=e@J.T
    return f,b,mjd,en,(s*sc*1000).tolist(),int(kk.sum())
def pf(mjd,ra=RA0,de=DE0):
    s=get_sun(Time(mjd,format='mjd')).cartesian.xyz.to_value('AU');R=-s # earth bary-ish
    a,d=np.radians(ra),np.radians(de)
    return R[0]*np.sin(a)-R[1]*np.cos(a),R[0]*np.cos(a)*np.sin(d)+R[1]*np.sin(a)*np.sin(d)-R[2]*np.cos(d)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    L=files();print(len(L))
    with ProcessPoolExecutor(3) as p:R=[r for r in p.map(one,L.items()) if r[3] is not None]
    R.sort(key=lambda r:r[2]);i0=np.where(g['id']==TID)[0][0]
    m=np.array([r[2] for r in R]);E=np.array([r[3] for r in R])
    np.savez('pm.npz',m=m,E=E,b=np.array([r[1] for r in R]))
    near=np.isfinite(E).all(2)&(abs(gm-gm[i0])<.35)[None];
    for k,r in enumerate(R):
        q=E[k][near[k]];sd=1.4826*np.median(abs(q-np.median(q,0)),0)
        print('%.3f %-10s resid from Gaia prediction E %+6.1f N %+6.1f mas; field G=20.1 scatter %.0f %.0f n%d'%(2000+(r[2]-51544.5)/365.25,r[1],*E[k,i0],*sd,len(q)),'bright tie',np.round(r[4],0),r[5])
