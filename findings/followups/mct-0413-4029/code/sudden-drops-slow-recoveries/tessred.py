"""TESS cutouts: PSF-weighted aperture with background and common-mode regression, then a Lomb-Scargle search 5 min - 5 d. Injection gives the amplitude that would be found. usage tessred.py"""
import os;os.environ["OPENBLAS_NUM_THREADS"]="1"
import glob,numpy as np,warnings;warnings.simplefilter("ignore")
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
from getgaia import S
import pandas as pd
def job(f):
    k=os.path.basename(f)[0];H=fits.open(f);d=H[1].data;t=d["TIME"];F=d["FLUX"].astype(float);ok=np.isfinite(t)&(d["QUALITY"]==0)&(np.nansum(F,(1,2))!=0);t,F=t[ok],np.nan_to_num(F[ok]);x,y=[float(v) for v in WCS(H[2].header).all_world2pix(*S[k],0)]
    G=pd.read_csv(f"gaia_{k}.csv");g0=G.g.iloc[0];yy,xx=np.mgrid[:F.shape[1],:F.shape[2]];med=np.median(F,0);r=np.hypot(xx-x,yy-y);bg=(med<np.percentile(med,30))&(r>2.5);B=np.median(F[:,bg],1);A=F-B[:,None,None]
    w=np.exp(-.5*(r/.8)**2);w[r>2]=0;s=(A*w).sum((1,2))/(w**2).sum()*(2*np.pi*.8**2)/ (2*np.pi*.8**2)
    P=A[:,r>2.8];P=P-np.median(P,0);P/=P.std(0)+1e-9;U,_,_=np.linalg.svd(P-P.mean(0),full_matrices=False);X=np.c_[B/B.std(),U[:,:6]*len(t)**.5,np.ones(len(t))]
    q=np.ones(len(t),bool)
    for i in range(5): c,*_=np.linalg.lstsq(X[q],s[q],rcond=None);z=s-X@c;q=abs(z-np.median(z[q]))<4*1.4826*np.median(abs(z[q]-np.median(z[q])))
    # expected flux of the star: TESS zero point 20.44, T about G+0.1 for a hot star
    fexp=10**(-.4*(g0+.2-20.44))*w[r<9].sum()/ (w**2).sum()/(2*np.pi*.8**2)
    t,z=t[q],z[q]/fexp;dt=np.median(np.diff(t));fr=np.arange(.2,min(.5/dt,280),.1/(t[-1]-t[0]));p=LombScargle(t,z).power(fr,normalization="psd",method="fast");a=np.sqrt(4*p/len(t)*1) if 0 else None
    ls=LombScargle(t,z);pw=ls.power(fr,method="fast");i=pw.argmax();amp=np.sqrt(2*pw*z.var()*1) if 0 else np.sqrt(2*pw)*z.std();lim=np.sqrt(2*ls.false_alarm_level(.001,maximum_frequency=fr[-1]))*z.std()
    hi=fr>1.5;j=np.where(hi)[0][pw[hi].argmax()]
    return dict(f=os.path.basename(f),cad_min=round(dt*1440,1),n=len(t),flux=round(fexp,1),best_P_d=round(1/fr[i],4),amp=round(amp[i]*100,2),P_short_h=round(24/fr[j],3),amp_short=round(amp[j]*100,2),fap3_amp=round(float(lim)*100,2)),(t,z)
if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as p: R=list(p.map(job,sorted(glob.glob("tess/*.fits"))))
    T=pd.DataFrame([r[0] for r in R]);T.to_csv("tess.csv",index=False);print(T.to_string())
    np.savez("tess_lc.npz",**{r[0]["f"][:-5]:np.array(r[1]) for r in R})
