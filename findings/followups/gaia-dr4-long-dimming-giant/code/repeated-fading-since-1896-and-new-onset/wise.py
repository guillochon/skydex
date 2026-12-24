"""Deblended W1/W2 per 6-month epoch from time-resolved unWISE coadds. PSF = median of field stars in the same coadd; all Gaia/CatWISE stars near the target fitted together at fixed positions."""
import numpy as np,pandas as pd,json,glob,sys
from astropy.io import fits;from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
RA,DE=241.0878799,-59.3232801
C=pd.read_csv("catwise_field.csv");G=pd.read_csv("gaia_cone.csv");cd=np.cos(np.radians(DE))
R=9;yy,xx=np.mgrid[-R:R+1,-R:R+1]
g0=G[(G.sep<32)&((G.g<17.2)|(G.sep<.5))].copy()      # scene: bright neighbours + target
def load(e,b):
    f=f"unw/{e:03d}_w{b}_img-m";h=json.load(open(f+".json"));H=fits.Header.fromstring(h["hdr"],sep="\n");w=WCS(H);return np.load(f+".npy").astype(float),w,h["y0"],(H["MJDMIN"]+H["MJDMAX"])/2
def shift(im,x,y,R=R):
    return map_coordinates(im,[y+np.mgrid[-R:R+1,-R:R+1][0],x+np.mgrid[-R:R+1,-R:R+1][1]],order=3,mode="nearest")
def psf(im,w,y0,b):
    x,y=w.all_world2pix(C.ra,C.dec,0);y=y-y0;m=C[f"w{b}mpro"].values;S=[];U=[]
    for i in np.where((m>8.3)&(m<11.6)&(np.hypot((C.ra-RA)*cd,C.dec-DE)*3600>60))[0]:
        if not(R+3<x[i]<im.shape[1]-R-3 and R+3<y[i]<im.shape[0]-R-3): continue
        d=np.hypot(x-x[i],y-y[i]);d[i]=99
        if ((d<7)&(m<m[i]+3.5)).any() or ((d<13)&(m<m[i]+1)).any(): continue
        # recentre
        s=shift(im,x[i],y[i]);k=np.hypot(xx,yy)<3;f=s-np.median(s[np.hypot(xx,yy)>7.5]);dx=(f*xx)[k].sum()/f[k].sum();dy=(f*yy)[k].sum()/f[k].sum()
        if np.hypot(dx,dy)>.5: continue
        U.append((dx,dy));s=shift(im,x[i]+dx*1.3,y[i]+dy*1.3);s=s-np.median(s[np.hypot(xx,yy)>7.5]);S.append(s/s[np.hypot(xx,yy)<6].sum())
    P=np.median(S,0);P=np.where(np.hypot(xx,yy)<8.5,P,0);return P/P[np.hypot(xx,yy)<6].sum(),len(S),np.median(U,0),np.std(S,0)
def fit(im,x,y,tx,ty,P,r=9,free=True):
    j0,i0=int(round(ty)),int(round(tx));Y,X=np.mgrid[j0-r:j0+r+1,i0-r:i0+r+1];D=im[j0-r:j0+r+1,i0-r:i0+r+1].ravel()
    def mk(ox,oy): return np.array([map_coordinates(P,[Y-b-oy+R,X-a-ox+R],order=3,mode="constant").ravel() for a,b in zip(x,y)]+[np.ones(D.size)]).T
    best=None;ox=oy=0
    for _ in range(4):
        A=mk(ox,oy);p=np.linalg.lstsq(A,D,rcond=None)[0];res=D-A@p
        if not free: break
        gx=(mk(ox+.05,oy)@p-mk(ox-.05,oy)@p)/.1;gy=(mk(ox,oy+.05)@p-mk(ox,oy-.05)@p)/.1
        q=np.linalg.lstsq(np.c_[A,gx,gy],D,rcond=None)[0];ox+=np.clip(q[-2],-.4,.4);oy+=np.clip(q[-1],-.4,.4)
    s=res.std();Ci=np.linalg.inv(A.T@A);return p,np.sqrt(np.diag(Ci))*s,ox,oy,res.reshape(Y.shape),D.reshape(Y.shape)
if __name__=="__main__":
    O=[]
    for b in(1,2):
        for e in range(23):
            im,w,y0,mj=load(e,b);im=np.nan_to_num(im);P,n,u,sd=psf(im,w,y0,b)
            x,y=w.all_world2pix(g0.ra,g0.dec,0);y=y-y0;tx,ty=x[np.argmin(g0.sep)],y[np.argmin(g0.sep)]
            p,s,ox,oy,res,D=fit(im,x,y,tx,ty,P)
            i=np.argmin(g0.sep.values);k=np.argmin(abs(g0.g.values-13.871)+10*(g0.sep.values>9))
            O.append(dict(band=b,epoch=e,mjd=mj,yr=2000+(mj-51544.5)/365.25,npsf=n,flux=p[i],eflux=s[i],bright=p[k],m=22.5-2.5*np.log10(max(p[i],1)),mb=22.5-2.5*np.log10(p[k]),ox=ox,oy=oy,rms=res.std()))
    O=pd.DataFrame(O);O.to_csv("wise_epochs.csv",index=False);print(g0[["sep","g"]].to_string());print(O.round(3).to_string())
