"""Same photometry (smphot.phot) on DECam CCDs. usage: dcphot.py -> dc_all.csv (adds new files only)"""
import glob,os,numpy as np,pandas as pd,json
from multiprocessing import Pool
from astropy.io import fits
from astropy.wcs import WCS
import smphot as sp
import warnings; warnings.simplefilter("ignore")
def one(f):
    b=os.path.basename(f);k=b[0]
    try:
        with fits.open(f) as H:
            h0=H[0].header;x=[a for a in H if a.header.get("NAXIS")==2 and a.data is not None][0];im=x.data.astype(float);w=WCS(x.header);h=x.header
            g=lambda c:h0.get(c,h.get(c));exp=float(g("EXPTIME"));t=float(g("MJD-OBS"))+exp/172800;flt=str(g("FILTER"))
        im[im==0]=np.nan;pix=.263;band=flt.split()[0];S=exp/90
        r=sp.phot(im,w,sp.gaia(k,t),pix,16.7+(2.5*np.log10(S) if S<1 else 0),19.3,float(g("SATURATE") or 40000)*.8,None)
        if r is None: return f,"few psf stars "+flt
        T,fw,n,off=r;T["k"],T["id"],T["band"],T["mjd"],T["exp"],T["fwhm"],T["npsf"],T["off"]=k,b.split(".")[0],band,t,exp,fw,n,np.hypot(*off);return f,T
    except Exception as e: return f,repr(e)[:150]
if __name__=="__main__":
    old=pd.read_csv("dc_all.csv") if os.path.exists("dc_all.csv") else None;done=set(old.id) if old is not None else set()
    F=[f for f in sorted(glob.glob("dc/*.fits.fz")) if os.path.basename(f).split(".")[0] not in done]
    with Pool(2) as p: R=p.map(one,F,chunksize=1)
    for f,t in R:
        if isinstance(t,str): print(f,t)
    A=[t for f,t in R if not isinstance(t,str)]
    if A: pd.concat(([old] if old is not None else [])+A).to_csv("dc_all.csv",index=False)
    print("new",len(A),"total",len(done)+len(A))
