"""Pixel photometry of DASCH a-series cutouts. Scene fit (target + Gaia neighbours) with an empirical PSF, plate density to magnitude from field stars.
Reference magnitudes: photographic B from Gaia (Riello-type relation BP-based): use g(blue)=BP+0.35*(BP-RP)... slope is fitted per plate."""
import numpy as np,pandas as pd,glob,os,sys,warnings;warnings.simplefilter("ignore")
from astropy.io import fits;from astropy.wcs import WCS
from scipy.ndimage import map_coordinates,median_filter
from dl4 import L
RA,DE=241.0878829,-59.3232779;cd=np.cos(np.radians(DE))
G=pd.read_csv("gaia_cone.csv");G=G[G.g<17.8].reset_index(drop=True);G["c"]=(G.bp-G.rp).fillna(1.3);G["bpx"]=G.bp.fillna(G.g+.45)
X=(G.ra.values-RA)*cd*3600;Y=(G.dec.values-DE)*3600;tg=np.argmin(G.sep.values)
D=L("t").drop_duplicates(["series","plate_number"]).set_index(["series","plate_number"])
def run(f,ret=False):
    b=os.path.basename(f)[:-5].split("_")[0];s="".join(c for c in b if c.isalpha());n=int(b[len(s):]);r=D.loc[(s,n)]
    H=fits.open(f);h=next(x for x in H if x.data is not None);w=WCS(h.header);im=np.nan_to_num(h.data.astype(float));A=w.pixel_scale_matrix;ps=np.sqrt(abs(np.linalg.det(A)))*3600
    if np.median(im)>np.percentile(im,1)+np.percentile(im,99)-np.median(im)+0 : im=-im
    dt=(r.yr-2016)/3.6e6;ra=G.ra+G.pmra.fillna(0)*dt/cd;de=G.dec+G.pmdec.fillna(0)*dt
    x,y=w.all_world2pix(ra,de,0);ny,nx=im.shape;ok=(x>25)&(x<nx-25)&(y>25)&(y<ny-25)
    if not ok[tg]: return None
    # background
    from scipy.ndimage import zoom
    k=40;gb=np.array([[np.median(im[j:j+k,i:i+k]) for i in range(0,nx-k+1,k)] for j in range(0,ny-k+1,k)]);gb=median_filter(gb,3);cj=(np.arange(ny)-k/2+.5)/k;ci=(np.arange(nx)-k/2+.5)/k
    im=im-map_coordinates(gb,np.meshgrid(cj,ci,indexing="ij"),order=1,mode="nearest")
    # local astrometric refinement from stars G 11-14.5
    def cen(xx,yy,rr=5):
        i,j=int(round(xx)),int(round(yy));c=np.clip(im[j-rr:j+rr+1,i-rr:i+rr+1],0,None);q=np.mgrid[-rr:rr+1,-rr:rr+1];t=c.sum();return (c*q[1]).sum()/t+i-xx,(c*q[0]).sum()/t+j-yy
    nn=np.array([np.sort(np.hypot(X-a,Y-b))[1] for a,b in zip(X,Y)])
    # brightness contrast isolation
    br=[i for i in np.where(ok&(G.g<14.8)&(G.g>10.5))[0] if not ((np.hypot(X-X[i],Y-Y[i])<18)&(G.g<G.g[i]+2)).sum()>1]
    off=np.array([cen(x[i],y[i]) for i in br]);m=np.median(off,0);g=np.hypot(*(off-m).T)<3
    M=np.c_[np.ones(g.sum()),X[br][g],Y[br][g]];co=np.linalg.lstsq(M,off[g],rcond=None)[0];C=np.c_[np.ones(len(X)),X,Y]@co;x=x+C[:,0];y=y+C[:,1]
    return dict(im=im,x=x,y=y,ok=ok,r=r,ps=ps,br=br,name=b,ast=np.std(off[g]-M@co,0)*ps,nn=nn)
R=11;q=np.mgrid[-R:R+1,-R:R+1]
def psf(o,mlo,mhi):
    S=[]
    for i in np.where(o["ok"]&G.bpx.between(mlo,mhi))[0]:
        if ((np.hypot(X-X[i],Y-Y[i])<20)&(G.g<G.g[i]+2.5)).sum()>1 or i==tg: continue
        s=map_coordinates(o["im"],[o["y"][i]+q[0],o["x"][i]+q[1]],order=3);t=s[np.hypot(*q)<3].sum()
        if t>0: S.append(s/t)
    P=np.median(S,0);P=np.clip(P-np.median(P[np.hypot(*q)>9]),0,None);return P/P.sum(),len(S)
def scene(o,i,P,rad=9):
    x,y,im=o["x"],o["y"],o["im"];j0,i0=int(round(y[i])),int(round(x[i]));YY,XX=np.mgrid[j0-rad:j0+rad+1,i0-rad:i0+rad+1];near=np.where(np.hypot(x-x[i],y-y[i])<rad+5)[0];near=[k for k in near if k==i or G.g[k]<17.4]
    # merge stars closer than 2.5 arcsec to a brighter one
    keep=[]
    for k in sorted(near,key=lambda k:(k!=i,G.g[k])):
        if all(np.hypot(X[k]-X[l],Y[k]-Y[l])>2.5 for l in keep): keep.append(k)
    A=np.array([map_coordinates(P,[YY-y[k]+R,XX-x[k]+R],order=1,mode="constant").ravel() for k in keep]+[np.ones(XX.size)]).T;W=im[j0-rad:j0+rad+1,i0-rad:i0+rad+1].ravel();p=np.linalg.lstsq(A,W,rcond=None)[0];res=W-A@p;return p[0],res.std()*np.sqrt(np.linalg.inv(A.T@A)[0,0]),res.reshape(XX.shape),W.reshape(XX.shape)
def measure(f,full=False):
    o=run(f)
    if o is None: return None
    P,n=psf(o,14.2,16.2);nn=o["nn"]
    # calibration + controls: isolated stars BP 13.8-17.6
    I=[i for i in np.where(o["ok"]&G.bpx.between(14.3,17.7))[0] if i!=tg and (((np.hypot(X-X[i],Y-Y[i])<9)&(G.g<G.g[i]+1.5)).sum()==1)]
    I=[i for i in I if np.hypot(X[i],Y[i])<560];F=np.array([scene(o,i,P)[:2] for i in I]);ft,et,res,W=scene(o,tg,P)
    c=G.c.values[I];b=G.bpx.values[I];pos=F[:,0]>0;return o,ft,et,F,np.array(I),P,n,res,W
if __name__=="__main__":
    for f in sys.argv[1:]:
        o,ft,et,F,I,P,n,res,W=measure(f);b=G.bpx.values[I];print(o["name"],round(o["r"].yr,2),"psf stars",n,"ast",o["ast"].round(2),"target",round(ft),round(et),"snr",round(ft/et,1))
        for lo in np.arange(14.4,17.6,.4):
            k=(b>lo)&(b<lo+.4);print("   BP",round(lo+.2,1),k.sum(),np.round(np.percentile(F[k,0],[16,50,84])))
