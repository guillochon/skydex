import numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
from astropy.io import fits;from astropy.wcs import WCS;from astropy.coordinates import SkyCoord
from photutils.aperture import *
import matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
W=pd.read_csv("wd.csv");W["source_id"]=W.source_id.astype("int64");SID=1540632634823343232;o=[];im={}
def ap(img,X,Y,pix,r=3.):
    X,Y=np.atleast_1d(X),np.atleast_1d(Y);A=CircularAperture(np.c_[X,Y],r/pix);N=CircularAnnulus(np.c_[X,Y],10/pix,20/pix);bg=np.array([np.median(m.multiply(img)[m.data>0]) if m.multiply(img) is not None else np.nan for m in N.to_mask()]);return aperture_photometry(img,A)["aperture_sum"].value-bg*A.area
rng=np.random.default_rng(2)
for s in ("poss1_red","poss1_blue"):
    for r in W.itertuples():
        h=fits.open(f"wdcut/{r.source_id}_{s}.fits")[0];img=h.data.astype(float);w=WCS(h.header);pix=w.proj_plane_pixel_scales()[0].value*3600;yr=float(h.header["DATE-OBS"][:4])+.5;dt=yr-2016
        x,y=w.world_to_pixel(SkyCoord(r.ra+r.pmra*dt/3.6e6/np.cos(np.radians(r.dec)),r.dec+r.pmdec*dt/3.6e6,unit="deg"));x,y=float(x),float(y)
        e=22/pix;X,Y=rng.uniform(e,img.shape[1]-e,500),rng.uniform(e,img.shape[0]-e,500);E=ap(img,X,Y,pix);md=np.median(E);nz=1.4826*np.median(abs(E-md));md=np.median(E[abs(E-md)<3*nz])
        # best aperture position within 3.4" (plate solution errors reach ~2.3"), and at the nominal position
        g=np.arange(-2,2.01,.5)*1.7/pix;GX,GY=np.meshgrid(x+g,y+g);k=np.hypot(GX-x,GY-y)*pix<3.5;v=ap(img,GX[k],GY[k],pix)-md
        # chance level of the maximum: same search at random empty places
        o.append(dict(sid=r.source_id,g=r.gmag,c=r.bp_rp,plate=h.header["PLTLABEL"],surv=s[6:],date=h.header["DATE-OBS"][:16],snr0=(ap(img,x,y,pix)[0]-md)/nz,snrmax=v.max()/nz,noise=nz));im[(r.source_id,s)]=(img,x,y,pix)
T=pd.DataFrame(o);T.to_csv("wdphot.csv",index=False)
for s,t in T.groupby("surv"):
    print(s);print(t.sort_values(["plate","snrmax"]).round(2).drop(columns=["surv"]).to_string())
R=T[(T.surv=="red")].sort_values("snrmax");fig,ax=plt.subplots(5,8,figsize=(14,9))
for a,r in zip(ax.flat,R.itertuples()):
    img,x,y,pix=im[(r.sid,"poss1_red")];m=np.median(img);sg=1.48*np.median(abs(img-m));a.imshow(img,origin="lower",cmap="gray_r",vmin=m-2*sg,vmax=m+7*sg);q=25/pix;a.set_xlim(x-q,x+q);a.set_ylim(y-q,y+q);a.plot(x,y,"o",mfc="none",mec="r",ms=14);a.set_title(("TARGET " if r.sid==SID else "")+f"{r.plate} G{r.g:.2f} {r.snrmax:.1f}",fontsize=8);a.set_xticks([]);a.set_yticks([])
fig.tight_layout();fig.savefig("wd_red.png",dpi=65)
