"""Localise the event excess on time-resolved unWISE coadds (Meisner et al.; tile 3104p242, epochs 0-22), event epoch minus the mean of same-parity epochs, with field stars and injections as controls.
Needs the coadd rows (portal.nersc.gov/project/cosmo/temp/ameisner/neo11) in unw/ and the CatWISE table; provided as a record of the method."""
import json,glob,numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift as sh,map_coordinates
from scipy.optimize import least_squares
RA,DE=311.0696418,23.8900145;C=pd.read_csv("irsa_catwise_2020.csv");res={}
for b in(1,2):
    I=[];M=[]
    for e in range(23):
        j=json.load(open(f"unw/{e:03d}_w{b}_img-m.json"));h=fits.Header.fromstring(j["hdr"],sep="\n");I.append(np.load(f"unw/{e:03d}_w{b}_img-m.npy").astype(float));M.append((h["MJDMIN"]+h["MJDMAX"])/2)
    I=np.array(I);M=np.array(M);w=WCS(h);x,y=w.all_world2pix(C.ra,C.dec,0);y=y-j["y0"];xt,yt=map(float,w.all_world2pix(RA,DE,0));yt-=j["y0"]
    ie=int(np.argmin(abs(M-59144)));print("W",b,"event epoch",ie,M[ie])
    m=C[f"w{b}mpro"].values;near=np.array([((np.hypot(x-a,y-c)<5)&(m<m[i]+1.5)).sum()==1 for i,(a,c) in enumerate(zip(x,y))]);ok=(abs(x-xt)<250)&(x>12)&(x<I.shape[2]-12)&(y>12)&(y<I.shape[1]-12)
    S=np.where(ok&near&(m>9)&(m<13.3)&(np.hypot(x-xt,y-yt)>12))[0];ref=np.median(I,0);J=[]
    for e in range(23):
        P=[]
        for i in S:
            a,c=int(round(x[i])),int(round(y[i]));s=I[e][c-4:c+5,a-4:a+5];r=ref[c-4:c+5,a-4:a+5];gy,gx=np.gradient(r);A=np.c_[r.ravel(),-gx.ravel(),-gy.ravel(),np.ones(81)];q=np.linalg.lstsq(A,s.ravel(),rcond=None)[0];P.append([q[0],q[1]/q[0],q[2]/q[0]])
        P=np.median(P,0);J.append(sh(I[e]/P[0],(-P[2],-P[1]),order=3))
    J=np.array(J);same=[e for e in range(23) if e!=ie and M[e]>56600 and (e-ie)%2==0];d=J[ie]-J[same].mean(0)
    T=[]
    for i in S:
        a,c=int(round(x[i])),int(round(y[i]));s=sh(ref[c-9:c+10,a-9:a+10],(-(y[i]-c),-(x[i]-a)),order=3);s=s-np.median(np.r_[s[0],s[-1]]) if s.shape==(19,19) else None
        if s is not None: T.append(s/s[3:-3,3:-3].sum())
    psf=np.median(T,0);psf/=psf.sum()
    def mod(fx,fy,r=4): g=np.mgrid[-r:r+1,-r:r+1].astype(float);return map_coordinates(psf,[g[0]-fy+9,g[1]-fx+9],order=3)
    def fit(im,X,Y,free=True,r=4):
        a,c=int(round(X)),int(round(Y));s=im[c-r:c+r+1,a-r:a+r+1];q=np.linalg.lstsq(np.c_[mod(X-a,Y-c).ravel(),np.ones(s.size)],s.ravel(),rcond=None)[0]
        if not free: return q[0]
        return least_squares(lambda p:(p[0]*mod(X-a+p[1],Y-c+p[2])+p[3]-s).ravel(),[q[0],0,0,q[1]],x_scale=[abs(q[0])+1,1,1,1]).x[:3]
    f0=fit(ref,xt,yt);k=fit(d,xt,yt);s=2.75;ctl=np.where(ok&near&(abs(m-13.85)<.6)&(np.hypot(x-xt,y-yt)>12))[0]
    fr=np.array([fit(d,x[i],y[i],False)/fit(ref,x[i],y[i],False) for i in ctl]);off=[]
    for i in ctl:
        dd=d.copy();a,c=int(round(x[i])),int(round(y[i]));dd[c-6:c+7,a-6:a+7]+=k[0]*mod(x[i]-a,y[i]-c,6);q=fit(dd,x[i],y[i]);off.append(np.hypot(q[1],q[2])*s)
    print(f"  excess/star {k[0]/f0[0]:.3f}, offset from Gaia E {-k[1]*s:.2f} N {k[2]*s:.2f}; star itself {-f0[1]*s:.2f} {f0[2]*s:.2f}; controls n={len(ctl)} rms {1.48*np.median(abs(fr-np.median(fr))):.3f} max {abs(fr).max():.3f}; injected offsets 68/95% {np.percentile(off,[68,95]).round(2)}")
    lc=[fit(J[e],xt,yt,False) for e in range(23)];print("  epochs",[(round(2000+(M[e]-51544.5)/365.25,1),round(lc[e]/np.median(lc),3)) for e in range(23)])
    a,c=int(round(xt)),int(round(yt));np.savez(f"uw{b}.npz",ref=ref[c-12:c+13,a-12:a+13],ev=J[ie][c-12:c+13,a-12:a+13],d=d[c-12:c+13,a-12:a+13])
