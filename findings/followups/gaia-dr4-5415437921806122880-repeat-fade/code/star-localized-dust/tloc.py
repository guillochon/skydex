"""Position and depth of the TESS variability: regress every pixel on the star-pixel light curve, fit a 2-D Gaussian to the slope image."""
import numpy as np,pandas as pd,warnings,json;warnings.simplefilter("ignore")
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
g=pd.read_csv("cone.csv");out={};LC=[]
Tm=lambda G,c:G-(-.00522555*c**3+.0891337*c**2-.633923*c+.0324473)-0 # Stassun+19, wrong sign guard below
def Tmag(G,c): return G-.00522555*c**3+.0891337*c**2-.633923*c+.0324473
T0=Tmag(16.017,1.081);F0=10**(-.4*(T0-20.44));print("T mag",round(T0,2),"e/s",round(F0,1))
from scipy.special import erf
def gau(p,n=13):
    y,x=np.mgrid[0:n,0:n];s=p[3]*1.41421;e=lambda z,c:(erf((z+.5-c)/s)-erf((z-.5-c)/s))/2;return p[2]*e(x,p[0])*e(y,p[1])
for s in(9,63,89,90,99,110):
    h=fits.open(f"tess/s{s}.fits");d=h[1].data;w=WCS(h[2].header);x,y=(float(np.asarray(v)) for v in w.all_world2pix(152.4021661,-43.3750749,0));q=d["QUALITY"]==0;t=d["TIME"][q]+56999.5;F=d["FLUX"][q].astype(float);i,j=round(x),round(y)
    k=np.isfinite(t)&np.isfinite(F[:,j,i]);t,F=t[k],F[k];m=max(1,round(3600*2/(np.median(np.diff(t))*86400)));N=len(t)//m;b=lambda z:np.nanmedian(z[:N*m].reshape(N,m,*z.shape[1:]),1);t,F=b(t),b(F)
    med=np.nanmedian(F,0);bg=np.nanmedian(F[:,med<np.nanpercentile(med,30)],1);ok=bg<np.nanpercentile(bg,80);t,F,bg=t[ok],F[ok],bg[ok]
    M=np.ones(med.shape,bool);M[max(0,j-2):j+3,max(0,i-2):i+3]=False;P=np.nan_to_num(F[:,M]/med[M]-1);U=np.linalg.svd(P-P.mean(0),full_matrices=False)[0];A=np.c_[np.ones(len(t)),bg/bg.std(),U[:,:4]]
    R=F-np.einsum("ij,jkl->ikl",A,np.linalg.lstsq(A,F.reshape(len(t),-1),rcond=None)[0].reshape(-1,13,13))
    r=R[:,j-1:j+2,i-1:i+2].sum((1,2));u=R[:,j,i]
    sl=np.einsum("i,ijk->jk",u,R)/(u*u).sum();var=np.array([np.std(R[:,a,c]-u*sl[a,c]) for a in range(13) for c in range(13)]).reshape(13,13)/np.sqrt((u*u).sum())
    Y,X=np.mgrid[0:13,0:13];box=(abs(X-i)<=2)&(abs(Y-j)<=2);f=lambda p:((gau(p)-sl)/np.hypot(var,.03))[box];z=least_squares(f,[x,y,3,.7],bounds=([x-3,y-3,.1,.35],[x+3,y+3,50,1.4]))
    c=w.all_pix2world([[z.x[0],z.x[1]]],0)[0];dE,dN=(c[0]-152.4021661)*2616.8,(c[1]+43.3750749)*3600;er=21*np.sqrt(np.diag(np.linalg.inv(z.jac.T@z.jac))[:2].mean())
    # detrended curve scaled to the star: baseline = 90th percentile
    psf=gau([x,y,1,.7]);wt=psf*box;L=(R*wt).sum((1,2))/(wt*psf).sum()/F0;L-=np.percentile(L,90)
    print(s,"MJD %.0f-%.0f"%(t[0],t[-1]),"offset E %.1f N %.1f +- %.1f arcsec, sigma %.2f px"%(dE,dN,er,z.x[3]),"scatter %.3f"%np.std(L),"deepest %.2f at %.2f"%(L.min(),t[L.argmin()]));out[s]=[dE,dN,er,float(np.std(L)),float(L.min()),float(t[L.argmin()])]
    LC.append(pd.DataFrame(dict(sector=s,mjd=t.round(4),rel=(1+L).round(4))))
pd.concat(LC).to_csv("tess_lc.csv",index=False);json.dump(out,open("tess_loc.json","w"))
