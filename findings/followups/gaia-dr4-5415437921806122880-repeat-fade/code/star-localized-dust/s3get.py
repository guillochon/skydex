"""Rows around the star from each SPHEREx level-2 file on NASA's public S3 bucket, by HTTP range"""
import re,requests,io,os,time,psutil,warnings,numpy as np,threading,sys;warnings.simplefilter("ignore")
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
from astropy import log;log.setLevel("ERROR")
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
RA,DE=152.4021661,-43.3750749;K=[]
for c in("qr3","dr1"):
    for l in open(f"sia_spherex_{c}.csv",encoding="utf8").read().split("\n")[1:]:
        if l: K.append((re.search(r'"key":\s*"([^"]+)"',l)[1],re.search(r'"bucket_name":\s*"([^"]+)"',l)[1]))
print(len(K),K[0],K[-1],flush=True);L=threading.local();R=24;PSF={}
def rng(u,a,n):
    if not hasattr(L,"s"): L.s=requests.Session()
    for i in range(4):
        try:
            r=L.s.get(u,headers={"Range":f"bytes={a}-{a+n-1}"},timeout=30)
            if r.status_code==206: return r.content
            e=r.status_code
        except Exception as x: e=repr(x)[:60]
    raise RuntimeError(e)
def hdr(u,p,g):
    c=rng(u,p,g);n=0
    while c[n:n+80].rstrip()!=b"END":
        n+=80
        if n>=len(c): return hdr(u,p,g*2)
    return fits.Header.fromstring(c[:n].decode()),p+(n//2880+1)*2880
def size(h): 
    s=abs(h["BITPIX"])//8*h["NAXIS1"]*h["NAXIS2"]+h.get("PCOUNT",0);return (s+2879)//2880*2880
def g(k):
    key,b=k;fn="spx/"+key.split("/")[-1].replace(".fits","_cut.fits")
    if os.path.exists(fn): return
    u=f"https://{b}.s3.us-east-1.amazonaws.com/{key}"
    try:
        hi,di=hdr(u,2880,23040);w=WCS(hi);x,y=(float(np.asarray(v)) for v in w.all_world2pix(RA,DE,0));i,j=round(x),round(y);ny,nx=hi["NAXIS2"],hi["NAXIS1"]
        if not(3<i<nx-4 and 3<j<ny-4): open(fn+".off","w").close();return
        a,c=max(0,j-R),min(ny,j+R+1);p,q=max(0,i-R),min(nx,i+R+1);nr=c-a
        im=np.frombuffer(rng(u,di+a*nx*4,nr*nx*4),">f4").reshape(nr,nx)[:,p:q]
        hf,df=hdr(u,di+size(hi),17280);de=np.frombuffer(rng(u,df+a*8,nr*8),">i4").reshape(nr,2);heap=df+hf.get("THEAP",8*ny);o0=int(de[:,1].min());o1=int((de[:,1]+de[:,0]).max());hp=rng(u,heap+o0,o1-o0)
        h2=hf.copy();h2["NAXIS2"]=nr;h2["ZNAXIS2"]=nr;h2["PCOUNT"]=len(hp);h2.pop("THEAP",None);h2.pop("CHECKSUM",None);h2.pop("DATASUM",None);dn=np.c_[de[:,0],de[:,1]-o0].astype(">i4").tobytes()
        pad=lambda z:z+b"\0"*(-len(z)%2880);raw=fits.PrimaryHDU().header.tostring().encode()+h2.tostring().encode()+pad(dn+hp);fl=fits.open(io.BytesIO(raw))[1].data[:,p:q]
        hv,dv=hdr(u,df+size(hf),11520);va=np.frombuffer(rng(u,dv+a*nx*4,nr*nx*4),">f4").reshape(nr,nx)[:,p:q]
        hz,dz=hdr(u,dv+size(hv),11520);he,dd=hdr(u,dz+size(hz),5760);ns=he["NAXIS1"]
        xa,ya=x+1-hi["CRPIX1A"]+0,y+1-hi["CRPIX2A"]
        D=hi["DETECTOR"]
        mk=lambda d,n:fits.open(io.BytesIO(fits.PrimaryHDU().header.tostring().encode()+(lambda H:(H.__setitem__("NAXIS2",n),H.tostring().encode())[1])(he.copy())+pad(d)))[1]
        if D not in PSF: T=mk(rng(u,dd,ns*he["NAXIS2"]),he["NAXIS2"]).data;PSF[D]=(np.array(T["XCENTER"]),np.array(T["YCENTER"]))
        X,Y=PSF[D];m=int(np.argmin((X-xa)**2+(Y-ya)**2));E=mk(rng(u,dd+m*ns,ns),1)
        if abs(E.data["XCENTER"][0]-X[m])>1: raise RuntimeError("psf order")
        hw,dw=hdr(u,dd+size(he),5760);W=fits.open(io.BytesIO(fits.PrimaryHDU().header.tostring().encode()+hw.tostring().encode()+pad(rng(u,dw,hw["NAXIS1"]))))[1]
        H=hi.copy();H["CRPIX1"]-=p;H["CRPIX2"]-=a;H["CRPIX1A"]-=p;H["CRPIX2A"]-=a
        for z in("CHECKSUM","DATASUM"): H.pop(z,None)
        fits.HDUList([fits.PrimaryHDU(),fits.ImageHDU(im,H,name="IMAGE"),fits.ImageHDU(np.array(fl),name="FLAGS"),fits.ImageHDU(va,name="VARIANCE"),fits.BinTableHDU(E.data,E.header,name="EPSF"),fits.BinTableHDU(W.data,W.header,name="WCS-WAVE")]).writeto(fn+".t",overwrite=True);os.replace(fn+".t",fn)
    except Exception as x: print("FAIL",key[-50:],repr(x)[:150],flush=True)
t=time.time()
with ThreadPoolExecutor(10) as p:
    for i,_ in enumerate(p.map(g,K[:int(sys.argv[1])])):
        if i%50==0: print(i,round(time.time()-t),flush=True)
print("DONE",len(os.listdir("spx")),round(time.time()-t))
