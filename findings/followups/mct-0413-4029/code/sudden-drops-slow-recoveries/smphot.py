"""Forced PSF photometry on SkyMapper DR4 cutouts. The star and every Gaia DR3 source inside the fit box are fitted together (this separates star B from its 5.2" neighbour).
Flux is calibrated on field stars in the same cutout: zero point = median of (instrumental - reference), reference = Gaia synthetic-like colour polynomial fitted per frame.
usage: smphot.py X -> sm_<X>.csv (all sources)"""
import sys,glob,os,numpy as np,pandas as pd,warnings
from multiprocessing import Pool
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS
warnings.simplefilter("ignore")
def mof(p,dx,dy): a,b,c,be=p;return (1+np.clip(a*dx**2+b*dy**2+c*dx*dy,0,None))**(-be)
def cut(im,x,y,h):
    i,j=int(round(x)),int(round(y))
    if i-h<0 or j-h<0 or i+h>=im.shape[1] or j+h>=im.shape[0]: return None
    yy,xx=np.mgrid[-h:h+1,-h:h+1];return im[j-h:j+h+1,i-h:i+h+1],xx+i-x,yy+j-y
def gaia(k,mjd):
    G=pd.read_csv(f"gaia_{k}.csv");dt=(mjd-57388.5)/365.25;G["r0"]=G.ra+G.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(G.dec));G["d0"]=G.dec+G.pmdec.fillna(0)*dt/3.6e6;return G
def phot(im,w,G,pix,lo,hi,sat=None,mask=None):
    """returns table, fwhm, n psf stars, offset"""
    im=np.asarray(im,float).copy()
    if mask is not None: im[mask]=np.nan
    x,y=w.all_world2pix(G.r0.values,G.d0.values,0);g=G.g.fillna(21).values;ok=(x>8)&(y>8)&(x<im.shape[1]-9)&(y<im.shape[0]-9)
    if ok.sum()<6: return None
    h=int(np.ceil(6/pix));P=[]
    for i in np.where(ok&(g>lo)&(g<hi))[0]:
        d=np.hypot(x-x[i],y-y[i])*pix;d[i]=99
        if ((d<9)&(g<g[i]+2.5)).any(): continue
        s=cut(im,x[i],y[i],h)
        if s is None or np.isfinite(s[0]).mean()<.97 or (sat and np.nanmax(s[0])>sat): continue
        r=np.hypot(s[1],s[2])*pix;b=np.nanmedian(s[0][r>5]);f=np.nansum((s[0]-b)[r<4])
        if f>0: P.append((s[0]-b,s[1],s[2],f))
    P=sorted(P,key=lambda t:-t[3])[:25]
    if len(P)<4: return None
    def res(p):
        o=[]
        for s,dx,dy,f in P:
            m=mof(p[:4],dx-p[4],dy-p[5]);q=np.isfinite(s);a=(s*m)[q].sum()/(m[q]**2).sum();o.append((s-a*m)[q]/f*20)
        return np.concatenate(o)
    s0=.25*(pix/1.2)**2
    r=least_squares(res,[s0,s0,0,3,0,0],loss="soft_l1",f_scale=.05,bounds=([1e-4,1e-4,-3,1.3,-1.5/pix,-1.5/pix],[4,4,3,8,1.5/pix,1.5/pix]));p=r.x
    F=lambda a:2*np.sqrt((2**(1/p[3])-1)/a)*pix;fw=np.sqrt(F(p[0])*F(p[1]));X,Y=np.meshgrid(np.arange(-80,81),np.arange(-80,81));tot=mof(p[:4],X,Y).sum();hh=int(np.ceil(max(2*fw,4)/pix));out=[]
    x,y=x+p[4],y+p[5]
    for i in np.where(ok&((g<20.3)|(G.sep.values<1)))[0]:
        s=cut(im,x[i],y[i],hh)
        if s is None: continue
        q=np.isfinite(s[0]);core=np.hypot(s[1],s[2])*pix<fw*.7
        if q[core].mean()<.8: continue
        A=[mof(p[:4],s[1],s[2])[q]/tot,np.ones(q.sum())];D=np.hypot(x-x[i],y-y[i])*pix
        for j in np.where((D<hh*pix*1.3+fw)&(np.arange(len(x))!=i)&(D>.4*fw))[0]: A.append(mof(p[:4],s[1]-(x[j]-x[i]),s[2]-(y[j]-y[i]))[q]/tot)
        A=np.array(A).T;d=s[0][q];c,*_=np.linalg.lstsq(A,d,rcond=None);rr=d-A@c;sg=1.4826*np.median(abs(rr-np.median(rr)))
        try: C=np.linalg.inv(A.T@A)
        except Exception: continue
        # residual relative to the peak: a bad fit (artefact under the star) shows up here
        out.append((i,c[0],sg*np.sqrt(C[0,0]),q[core].mean(),float(np.abs(rr[core[q]]).max()/sg)))
    T=pd.DataFrame(out,columns=["i","flux","err","cov","resid"])
    for c in ("g","bp","rp","sep","vf"): T[c]=G[c].values[T.i]
    T["sid"]=G.source_id.values[T.i];return T,fw,len(P),(p[4]*pix,p[5]*pix)
def one(f):
    k,id_,b=os.path.basename(f)[:-5].split("_")
    try:
        H=fits.open(f);h=H[0].header;w=WCS(h);im=H[0].data;pix=float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600);M=fits.getdata(f.replace(".fits",".mask.fits"));mj=META.loc[(k,id_)];G=gaia(k,mj.mjd_obs)
        r=phot(im,w,G,pix,14.5,17.8 if mj.exptime>50 else 16.8,45000,M!=0)
        if r is None: return f,"few psf stars"
        T,fw,n,off=r;T["k"],T["id"],T["band"],T["mjd"],T["exp"],T["fwhm"],T["npsf"],T["off"]=k,id_,b,mj.mjd_obs+mj.exptime/172800,mj.exptime,fw,n,np.hypot(*off);return f,T
    except Exception as e: return f,repr(e)[:150]
META=pd.concat([pd.read_csv(f"smss_{k}.csv").assign(k=k) for k in "ACB"]).set_index(["k","unique_image_id"]) if os.path.exists("smss_A.csv") else None
if __name__=="__main__":
    k=sys.argv[1];F=[f for f in sorted(glob.glob(f"sm/{k}_*.fits")) if "mask" not in f]
    with Pool(2) as p: R=p.map(one,F,chunksize=2)
    for f,t in R:
        if isinstance(t,str): print(f,t)
    A=pd.concat([t for f,t in R if not isinstance(t,str)]);A.to_csv(f"sm_{k}.csv",index=False);print(k,A.id.nunique(),"frames",len(F))
