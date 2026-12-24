"""Rows around the star from the time-resolved unWISE coadds (Meisner et al.), by HTTP range -> unw/<e>_<band>.npy + header json"""
import requests,json,os,sys,numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
RA,DE=241.0878799,-59.3232801;B="https://portal.nersc.gov/project/cosmo/temp/ameisner/neo11"
s=requests.Session()
def g(a):
    e,b,k=a;f=f"unw/{e:03d}_w{b}_{k}.npy"
    if os.path.exists(f): return
    u=f"{B}/e{e:03d}/241/2419m591/unwise-2419m591-w{b}-{k}.fits"
    for i in range(3):
        try:
            r=s.get(u,headers={"Range":"bytes=0-28799"},timeout=20)
            if r.status_code==404: return e,b,404
            t=r.content;n=0
            while t[n:n+80].rstrip()!=b"END": n+=80
            hb=(n//2880+1)*2880;h=fits.Header.fromstring(t[:n].decode());w=WCS(h);x,y=w.all_world2pix(RA,DE,0)
            nx=h["NAXIS1"];y0=max(0,int(y)-90);y1=min(h["NAXIS2"],int(y)+91);bp=h["BITPIX"]
            r=s.get(u,headers={"Range":f"bytes={hb+y0*nx*abs(bp)//8}-{hb+y1*nx*abs(bp)//8-1}"},timeout=40)
            d=np.frombuffer(r.content,{-32:">f4",-64:">f8",32:">i4",16:">i2"}[bp]).reshape(y1-y0,nx).astype("f4")
            np.save(f,d);json.dump(dict(y0=y0,hdr=h.tostring(sep="\n")),open(f[:-3]+"json","w"));return
        except Exception as x: er=repr(x)[:80]
    return e,b,er
print([x for x in ThreadPoolExecutor(4).map(g,[(e,b,"img-m") for e in range(0,25) for b in(1,2)]) if x])
print(len(os.listdir("unw")))
