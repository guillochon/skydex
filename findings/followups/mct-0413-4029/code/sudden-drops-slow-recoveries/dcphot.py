"""PSF photometry of every Gaia source on each DECam CCD cutout (the hot star and its M dwarf are fitted together at fixed positions) -> dc_all.csv"""
import glob,os,numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
import smphot as sp
def one(f):
    b=os.path.basename(f);k=b[0]
    try:
        with fits.open(f) as H:
            h0=H[0].header;x=[a for a in H if a.header.get("NAXIS")==2 and a.data is not None][0];im=x.data.astype(float);w=WCS(x.header);h=x.header;g=lambda c:h0.get(c,h.get(c));exp=float(g("EXPTIME"));t=float(g("MJD-OBS"))+exp/172800;band=str(g("FILTER")).split()[0];sat=float(g("SATURATE") or 40000)
        im[im==0]=np.nan;G=sp.gaia(k,t);X,Y=w.all_world2pix(G.r0.iloc[0],G.d0.iloc[0],0);X,Y=int(X),int(Y);m=1100;y0,x0=max(0,Y-m),max(0,X-m);im=im[y0:Y+m,x0:X+m];w=w[y0:Y+m,x0:X+m] if 0 else w.slice((slice(y0,Y+m),slice(x0,X+m)))
        pk=np.nanmax(im[max(0,Y-y0-5):Y-y0+6,max(0,X-x0-5):X-x0+6]);S=exp/90;r=sp.phot(im,w,G,.263,16.2+(2.5*np.log10(S) if S<1 else 1.2*np.log10(S)),19.3,sat*.8,None)
        if r is None: return f"{b} few psf stars {band}"
        T,fw,n,off=r;T["k"],T["id"],T["band"],T["mjd"],T["exp"],T["fwhm"],T["npsf"],T["off"],T["peak"],T["sat"]=k,b.split(".")[0],band,t,exp,fw,n,np.hypot(*off),pk,sat;return T
    except Exception as e: return f"{b} {e!r}"[:200]
if __name__=="__main__":
    old=pd.read_csv("dc_all.csv") if os.path.exists("dc_all.csv") else None;done=set(old.id) if old is not None else set();F=[f for f in sorted(glob.glob("dc/*.fits.fz")) if os.path.basename(f).split(".")[0] not in done]
    with ProcessPoolExecutor(2) as p: R=list(p.map(one,F))
    A=[x for x in R if not isinstance(x,str)];print([x for x in R if isinstance(x,str)])
    if A: pd.concat(([old] if old is not None else [])+A).to_csv("dc_all.csv",index=False)
    print("new",len(A),"total",len(done)+len(A))
