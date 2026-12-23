"""Star B on DECam and SkyMapper: forced flux at 6 empty positions on the ring 5.2" from the G=14.9 neighbour (same distance as B), as a fraction of B's normal flux -> bring.csv. Measures the error left by the neighbour's wings."""
import glob,os,sys,numpy as np,pandas as pd,warnings
from multiprocessing import Pool
from astropy.io import fits
from astropy.wcs import WCS
import smphot as sp
warnings.simplefilter("ignore")
def aug(k,t):
    G=sp.gaia(k,t);n=G[G.sid==6447828831467402880].iloc[0] if "sid" in G else G[G.source_id==6447828831467402880].iloc[0];s=G.iloc[0];cd=np.cos(np.radians(n.d0));dx,dy=(s.r0-n.r0)*cd,s.d0-n.d0;R=[]
    for j in range(1,7):
        a=np.radians(j*360/7);x,y=dx*np.cos(a)-dy*np.sin(a),dx*np.sin(a)+dy*np.cos(a);R.append(dict(source_id=-j,r0=n.r0+x/cd,d0=n.d0+y,ra=n.r0+x/cd,dec=n.d0+y,g=20.0,sep=5))
    return pd.concat([G,pd.DataFrame(R)],ignore_index=True)
def one(f):
    try:
        if f[:2]=="dc":
            with fits.open(f) as H: h0,x=H[0].header,H[1];im=x.data.astype(float);w=WCS(x.header);e=float(h0["EXPTIME"]);t=float(h0["MJD-OBS"]);fl=h0["FILTER"].split()[0]
            im[im==0]=np.nan;pix,lo,hi,sat,M=.263,16.7+min(0,2.5*np.log10(e/90)),19.3,32000,None;src="DECam"
        else:
            H=fits.open(f);h=H[0].header;im,w,t,fl,src=H[0].data,WCS(h),h["MJD-OBS"],h["FILTER"].strip(),"SkyMapper";e=h["EXPTIME"];pix,lo,hi,sat=.497,14.5,17.8,45000;M=fits.getdata(f.replace(".fits",".mask.fits"))!=0
        r=sp.phot(im,w,aug("B",t),pix,lo,hi,sat,M);T,fw=r[0],r[1];s=T[T.sep<1].flux.iloc[0];z=T[T.sid<0].flux.values;ff=T[(T.g-17.707).abs()<.5]
        return dict(src=src,mjd=t,band=fl,exp=e,fwhm=fw,ring_mean=z.mean()/s,ring_sd=z.std()/s,ring_min=z.min()/s,ring_max=z.max()/s,n=len(z),err=float(T[T.sep<1].err.iloc[0]/s))
    except Exception as ex: return dict(src=f,band=repr(ex)[:80])
if __name__=="__main__":
    F=glob.glob("dc/B_*.fz")+[f for f in glob.glob("sm/B_*.fits") if "mask" not in f and fits.getheader(f)["EXPTIME"]>50]
    with Pool(2) as p: R=pd.DataFrame(p.map(one,F)).sort_values(["src","mjd"])
    R.to_csv("bring.csv",index=False);print(R.round(3).to_string())
