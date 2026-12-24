"""Forced PSF photometry on SPHEREx level-2 cutouts: target + CatWISE neighbours; and like stars in the same cutouts as controls."""
import glob,os,numpy as np,pandas as pd,warnings,psutil;warnings.simplefilter("ignore")
from astropy.io import fits
from astropy.wcs import WCS
from astropy import log;log.setLevel("ERROR")
from scipy.ndimage import map_coordinates
from scipy.interpolate import RegularGridInterpolator as RGI
from concurrent.futures import ProcessPoolExecutor
RA,DE=152.4021661,-43.3750749;cd=np.cos(np.radians(DE))
BAD=sum(1<<b for b in(0,1,2,6,7,9,10,11,15,17,19,20,22,23,24,25,26,27,28))
C=pd.read_csv("irsa_catwise_2020.csv");C["sep"]=np.hypot((C.ra-RA)*cd,C.dec-DE)*3600;C["dx"]=(C.ra-RA)*cd*3600;C["dy"]=(C.dec-DE)*3600
C=C[(C.w1mpro<18.0)].sort_values("sep").reset_index(drop=True)
T=[0]+[i for i in range(1,len(C)) if C.dx.abs()[i]<130 and C.dy.abs()[i]<130 and 12.2<C.w1mpro[i]<15 and (10**(-.4*C.w1mpro[(np.hypot(C.dx-C.dx[i],C.dy-C.dy[i])<13)])).sum()/10**(-.4*C.w1mpro[i])<1.35]
def psf(e,o,x0,y0,ny,nx):
    c=(e.shape[0]-1)/2;yy,xx=np.mgrid[0:ny,0:nx];return map_coordinates(e,[(c+o*(yy-y0)).ravel(),(c+o*(xx-x0)).ravel()],order=3,mode="constant").reshape(ny,nx)*o*o
def do(fn):
    out=[]
    try:
        h=fits.open(fn);hd=h["IMAGE"].header;I=h["IMAGE"].data.astype(float);V=h["VARIANCE"].data.astype(float);G=h["FLAGS"].data;w=WCS(hd);X,Y=w.all_world2pix(C.ra,C.dec,0)
        W=h["WCS-WAVE"].data;lam=RGI((W["Y"][0].astype(float),W["X"][0].astype(float)),W["VALUES"][0][...,0],bounds_error=False,fill_value=np.nan);dl=RGI((W["Y"][0].astype(float),W["X"][0].astype(float)),W["VALUES"][0][...,1],bounds_error=False,fill_value=np.nan)
        e=h["EPSF"].data;o=h["EPSF"].header["OVSMPX"]
        for t in T:
            x,y=X[t],Y[t];i,j=int(round(x)),int(round(y));r=3
            if i-r<0 or j-r<0 or i+r>=I.shape[1] or j+r>=I.shape[0]: continue
            xa,ya=x+1-hd["CRPIX1A"],y+1-hd["CRPIX2A"];E=e["EPSF"][np.argmin((e["XCENTER"]-xa)**2+(e["YCENTER"]-ya)**2)]
            s=(slice(j-r,j+r+1),slice(i-r,i+r+1));im,v,g=I[s],V[s],(G[s]&BAD)==0;g&=np.isfinite(im)&(v>0);n=2*r+1;yy,xx=np.mgrid[0:n,0:n]
            if (g&(np.hypot(xx-r,yy-r)<1.5)).sum()<7: continue
            K=[t]+[k for k in np.where((abs(X-i)<r+3)&(abs(Y-j)<r+3))[0] if k!=t]
            M=[psf(E,o,X[k]-i+r,Y[k]-j+r,n,n) for k in K]+[np.ones((n,n)),(xx-r)/n,(yy-r)/n];M=[m for q,m in enumerate(M) if q==0 or m[g].sum()>.25]
            A=np.array([m[g] for m in M]).T/np.sqrt(v[g])[:,None];b=im[g]/np.sqrt(v[g]);p=np.linalg.lstsq(A,b,rcond=None)[0];cov=np.linalg.pinv(A.T@A)
            q=w.all_pix2world([[x,y],[x+1,y],[x,y+1]],0);cc=np.cos(np.radians(q[0,1]));om=abs((q[1,0]-q[0,0])*cc*(q[2,1]-q[0,1])-(q[2,0]-q[0,0])*cc*(q[1,1]-q[0,1]))*(np.pi/180)**2*1e12
            chi=((b-A@p)**2).sum()/(len(b)-A.shape[1]);L=lam((ya+1,xa+1));out.append((os.path.basename(fn),hd["MJD-AVG"],hd["DETECTOR"],t,float(L),float(dl((ya+1,xa+1))),p[0]*om,cov[0,0]**.5*om,chi))
    except Exception as x: print(fn,repr(x)[:100])
    return out
if __name__=="__main__":
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    print(len(T),C.loc[T,["ra","dec","sep","w1mpro","w2mpro"]].to_string());f=sorted(glob.glob("spx/*_cut.fits"))
    with ProcessPoolExecutor(3) as p: R=[r for x in p.map(do,f,chunksize=8) for r in x]
    d=pd.DataFrame(R,columns="file mjd det star lam dlam f e chi".split());d.to_csv("spx_phot.csv",index=False);print(len(f),d.groupby("star").size().to_dict())
