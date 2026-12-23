"""TESS FFI cutouts: background from faint pixels of the 13x13 cut, then regression of the target pixel series on the cut's own common modes; returns flux as a series per sector.
usage: tessred.py -> tess_<X>.npz   aperture: PRF-weighted 3x3 at the star's position"""
import os;os.environ["OPENBLAS_NUM_THREADS"]="1"
import glob,numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from getgaia import S
def load(f):
    k=os.path.basename(f)[0];H=fits.open(f);d=H[1].data;t=d["TIME"];F=d["FLUX"].astype(float);q=d["QUALITY"];ok=np.isfinite(t)&(q==0)&(np.nansum(F,(1,2))!=0);w=WCS(H[2].header);x,y=w.all_world2pix(*S[k],0);dt=np.median(np.diff(t[ok]))*1440
    return k,t[ok],F[ok],float(x),float(y),dt
def series(t,F,x,y,sig=.75):
    yy,xx=np.mgrid[:F.shape[1],:F.shape[2]];med=np.nanmedian(F,0);r=np.hypot(xx-x,yy-y)
    bg=(med<np.percentile(med,25))&(r>2.5);B=np.nanmedian(F[:,bg],1);G=F-B[:,None,None]
    w=np.exp(-.5*(r/sig)**2);w[r>1.8]=0;f=(G*w).sum((1,2))/(w**2).sum()
    # nuisance: background, and the leading modes of the other pixels (pointing jitter, scattered light)
    o=(r>2.6);P=G[:,o];P=(P-np.median(P,0));P/=P.std(0)+1e-9
    U,s,_=np.linalg.svd(P-P.mean(0),full_matrices=False);X=np.c_[B/np.std(B),U[:,:5]*np.sqrt(len(t))]
    return f,X,B
def flat(t,f,X,win=1.0):
    """remove slow trend (running median, `win` days) and the nuisance modes, with clipped regression"""
    g=np.ones(len(t),bool);A=np.c_[X,np.ones(len(t))]
    seg=np.cumsum(np.r_[0,np.diff(t)>.4]);
    for i in range(4):
        c,*_=np.linalg.lstsq(A[g],f[g],rcond=None);r=f-A@c;g=abs(r-np.median(r[g]))<4*1.4826*np.median(abs(r[g]-np.median(r[g])))
    from scipy.ndimage import median_filter
    n=max(3,int(win/np.median(np.diff(t))))|1;o=np.empty(len(t))
    for g_ in np.unique(seg): i=seg==g_;o[i]=median_filter(r[i],size=min(n,i.sum()),mode="nearest")
    return r-o
def job(f):
    k,t,F,x,y,dt=load(f);F=F.astype(np.float32);s,X,B=series(t,F,x,y);h=flat(t,s,X)
    nb=max(1,int(round(60/dt)));m=len(h)//nb*nb;b=h[:m].reshape(-1,nb).mean(1);sd=1.4826*np.median(abs(b-np.median(b)))
    np.savez(f.replace(".fits",".npz"),t=t,h=h,s=s,B=B)
    return os.path.basename(f)+" cad %.1f min n %d"%(dt,len(t))+" xy %.1f %.1f"%(x,y)+" flux %.0f e/s"%np.median(s)+" 1h scatter %.2f e/s"%sd
if __name__=="__main__":
    from multiprocessing import Pool
    with Pool(2) as p:
        for r in p.imap(job,sorted(glob.glob("tess/*.fits"))): print(r,flush=True)
