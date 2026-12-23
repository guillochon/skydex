"""Download PS1 single-exposure warps listed in arch/ps1warp.txt, keep a 2000 px (8.3') crop around the star."""
import requests,os,time,io,warnings;warnings.simplefilter("ignore")
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
L=open("arch/ps1warp.txt").read().splitlines();h=L[0].split();R=[dict(zip(h,l.split())) for l in L[1:] if " warp " in l]
C=SkyCoord(189.19559029,43.82151447,unit="deg")
def g(x):
    f="warps/"+x["shortname"]
    if os.path.exists(f): return
    for i in range(4):
        try:
            r=requests.get("https://ps1images.stsci.edu"+x["filename"],timeout=300);r.raise_for_status()
            H=[k for k in fits.open(io.BytesIO(r.content)) if k.data is not None][0]
            c=Cutout2D(H.data,C,2000,wcs=WCS(H.header),mode="trim")
            hd=H.header.copy();hd.update(c.wcs.to_header());hd["MJDX"]=float(x["mjd"])
            for k in ("BLANK","BZERO","BSCALE"): hd.pop(k,None)
            fits.writeto(f,c.data.astype("f4"),hd,overwrite=True,output_verify="silentfix");print("ok",f,c.data.shape,flush=True);return
        except Exception as e: print(f,str(e)[:100],flush=True)
        time.sleep(5)
R.sort(key=lambda x:not(55690<float(x["mjd"])<56340))
with ThreadPoolExecutor(5) as p: list(p.map(g,R))
print("DONE",len(os.listdir("warps")))
