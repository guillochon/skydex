import glob,os,warnings,numpy as np,pandas as pd
warnings.simplefilter("ignore")
from multiprocessing import Pool
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from forced import *
C=SkyCoord(189.19559029,43.82151447,unit="deg")
def one(f):
    try:
        H=fits.open(f);h0=H[0].header
        for k,x in enumerate(H[1:],1):
            if x.header.get("NAXIS",0)!=2: continue
            w=WCS(x.header);px,py=w.all_world2pix(C.ra.deg,C.dec.deg,0)
            if not(20<px<x.header["NAXIS1"]-20 and 20<py<x.header["NAXIS2"]-20): continue
            pix=float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600);d=x.data.astype(float);d[d==0]=np.nan
            c=Cutout2D(d,C,int(14*60/pix),wcs=w,mode="trim")
            exp=h0.get("EXPTIME") or x.header.get("EXPTIME");t=float(h0.get("MJD-OBS") or x.header.get("MJD-OBS"))+exp/2/86400
            r=measure(c.data,c.wcs,t,pix,psfrange=(16.8,18.9))
            if r is None: return f,"few psf",(px,py)
            T,fw,n,off=r;T["file"]=os.path.basename(f)[:8];T["mjd"]=t;T["band"]=str(h0.get("FILTER") or h0.get("BAND"))[:4];T["fwhm"]=fw;T["exp"]=exp;T["npsf"]=n;T["off"]=np.hypot(*off);T["inst"]=h0.get("INSTRUME");return f,T,None
        return f,"star not on a chip",h0.get("FILTER")
    except Exception as e: return f,repr(e)[:150],None
if __name__=="__main__":
    F=sorted(glob.glob("nl/*.fits.fz"))
    with Pool(5) as p: R=p.map(one,F)
    A=[]
    for f,t,i in R:
        if isinstance(t,str): print(os.path.basename(f)[:8],t,i)
        else: A.append(t)
    A=pd.concat(A);A.to_csv("nl_raw.csv",index=False);print(A[A.sid==SID][["file","inst","band","mjd","flux","err","fwhm","npsf","off","exp"]].to_string())
