import glob,os,sys,pandas as pd,numpy as np
from multiprocessing import Pool
from astropy.io import fits
from forced import *
def one(f):
    H=fits.getheader(f);d=fits.getdata(f)
    for k in list(H):
        if k.startswith("PC00"): del H[k]
    try: r=measure(d,WCS(H),H["MJDX"],.25)
    except Exception as e: return f,str(e)
    if r is None: return f,"few psf stars"
    T,fw,n,off=r;T["file"]=os.path.basename(f);T["mjd"]=H["MJDX"];T["band"]=os.path.basename(f).split(".wrp.")[1][0];T["fwhm"]=fw;T["exp"]=H["EXPTIME"];T["npsf"]=n;T["off"]=np.hypot(*off);return f,T
if __name__=="__main__":
    F=sorted(glob.glob("warps/*.fits"))
    with Pool(6) as p: R=p.map(one,F)
    for f,t in R:
        if isinstance(t,str): print(os.path.basename(f),t)
    pd.concat([t for _,t in R if not isinstance(t,str)]).to_csv("ps1_raw.csv",index=False)
    A=pd.concat([t for _,t in R if not isinstance(t,str)]);s=A[A.sid==SID];print(s[["file","mjd","flux","err","fwhm","npsf","off","cov"]].to_string())
