"""Forced PSF photometry at Gaia DR3 positions (moved to the epoch) on one image. Moffat PSF fitted to field stars; flux and a local constant background are solved linearly at fixed positions."""
import numpy as np,pandas as pd,warnings
from scipy.optimize import least_squares
from astropy.wcs import WCS
warnings.simplefilter("ignore")
G=pd.read_csv("gaia_list.csv").fillna(dict(pmra=0,pmdec=0))
ISO=5.0
SID=4263267933419173376
def positions(mjd):
    dt=(mjd-57388.5)/365.25;return G.ra+G.pmra*dt/3.6e6/np.cos(np.radians(G.dec)),G.dec+G.pmdec*dt/3.6e6
def moffat(p,dx,dy):
    a,b,c,beta=p;return (1+a*dx**2+b*dy**2+c*dx*dy)**(-beta)
def stamp(img,x,y,h):
    ix,iy=int(round(x)),int(round(y))
    if ix-h<0 or iy-h<0 or ix+h>=img.shape[1] or iy+h>=img.shape[0]: return None
    s=img[iy-h:iy+h+1,ix-h:ix+h+1];yy,xx=np.mgrid[-h:h+1,-h:h+1];return s,xx+ix-x,yy+iy-y
def measure(img,wcs,mjd,pix,psfrange=(15.5,18.3),satur=None):
    img=np.asarray(img,float);ra,de=positions(mjd);x,y=wcs.all_world2pix(ra,de,0)
    ok=(x>5)&(y>5)&(x<img.shape[1]-6)&(y<img.shape[0]-6);g=G.gmag.values
    xy=np.c_[x,y];iso=np.ones(len(G),bool)
    for i in np.where(ok)[0]:
        d=np.hypot(x-x[i],y-y[i])*pix;d[i]=99;iso[i]=not ((d<ISO)&(g<g[i]+2.5)).any()
    h=int(round(5/pix));P=[]
    cand=np.where(ok&iso&(g>psfrange[0])&(g<psfrange[1]))[0];cand=cand[np.argsort(g[cand])]
    for i in cand:
        if len(P)>=22: break
        s=stamp(img,x[i],y[i],h)
        if s is None or np.isfinite(s[0]).mean()<.9 or (satur and np.nanmax(s[0])>satur): continue
        r=np.hypot(s[1],s[2])*pix;b=np.nanmedian(s[0][r>4]);f=np.nansum((s[0]-b)[r<3])
        if f>0:P.append((s[0]-b,s[1],s[2],f))
    if len(P)<4: return None
    # astrometric zero offset + PSF shape from all PSF stars
    def res(p):
        o=[]
        for (s,dx,dy,f) in P:
            m=moffat(p[:4],dx-p[4],dy-p[5]);q=np.isfinite(s);a=(s[q]*m[q]).sum()/(m[q]**2).sum();o.append(((s-a*m)[q]/(a*m.sum()/8)).ravel())
        return np.concatenate(o)
    s0=.25*pix**2/0.36;p0=[s0*1.0,s0*1.0,0,3,0,0]
    r=least_squares(res,p0,loss="soft_l1",f_scale=.02,bounds=([1e-4,1e-4,-5,1.2,-3/pix*.5,-3/pix*.5],[5,5,5,8,3/pix*.5,3/pix*.5]))
    p=r.x;fw=lambda a:2*np.sqrt((2**(1/p[3])-1)/a)*pix;fwhm=np.sqrt(fw(p[0])*fw(p[1]))
    hh=int(np.ceil(max(2.2*fwhm,3)/pix));mg=moffat(p[:4],*np.meshgrid(np.arange(-60,61),np.arange(-60,61)));tot=mg.sum()
    out=[]
    for i in np.where(ok&((g<18.5)|(G.source_id.values==SID)))[0]:
        s=stamp(img,x[i]+p[4],y[i]+p[5],hh)
        if s is None: continue
        q=np.isfinite(s[0]);core=np.hypot(s[1],s[2])*pix<fwhm
        if q[core].mean()<.75: continue
        m=moffat(p[:4],s[1],s[2])/tot;A=[m[q],np.ones(q.sum())]
        for j in np.where((np.hypot(x-x[i],y-y[i])*pix<(hh*pix*1.5+fwhm))&(np.arange(len(x))!=i))[0]: A.append((moffat(p[:4],s[1]-(x[j]-x[i]),s[2]-(y[j]-y[i]))/tot)[q])
        A=np.array(A).T;d=s[0][q];good=np.ones(len(d),bool)
        c,*_=np.linalg.lstsq(A,d,rcond=None);rr=d-A@c;sg=1.4826*np.median(abs(rr-np.median(rr)))
        try: C=np.linalg.inv(A.T@A)
        except Exception: continue
        out.append((i,c[0],sg*np.sqrt(C[0,0]),iso[i],q[core].mean()))
    T=pd.DataFrame(out,columns=["i","flux","err","iso","cov"]);T["g"]=g[T.i];T["bp_rp"]=G.bp_rp.values[T.i];T["sid"]=G.source_id.values[T.i];T["vf"]=G.vf.values[T.i]
    return T,fwhm,len(P),(p[4]*pix,p[5]*pix)
