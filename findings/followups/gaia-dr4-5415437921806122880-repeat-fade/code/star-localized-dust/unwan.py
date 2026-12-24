"""Where is the W2 (and W1) excess? Time-resolved unWISE coadds; late (2016.9-2024.4) minus early (2010.5-2015.5) by scan direction.
Controls: same difference photometry on field stars; injections of the same excess on field stars of like brightness."""
import json,numpy as np,pandas as pd,sys
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift as sh, map_coordinates
from scipy.optimize import least_squares
RA,DE=152.4021661,-43.3750749
C=pd.read_csv("irsa_catwise_2020.csv");rng=np.random.default_rng(1)
def load(b):
    I=[];M=[]
    for e in range(24):
        j=json.load(open(f"unw/{e:03d}_w{b}_img-m.json"));h=fits.Header.fromstring(j["hdr"],sep="\n");I.append(np.load(f"unw/{e:03d}_w{b}_img-m.npy").astype(float));M.append((h["MJDMIN"]+h["MJDMAX"])/2)
    return np.array(I),np.array(M),WCS(h),j["y0"]
def stamp(im,x,y,r=7):
    i,j=int(round(x)),int(round(y));return im[j-r:j+r+1,i-r:i+r+1],x-i,y-j
OUT={}
for b in(1,2):
    I,M,w,y0=load(b);x,y=w.all_world2pix(C.ra,C.dec,0);y=y-y0;C["x"],C["y"]=x,y;xt,yt=(float(q) for q in w.all_world2pix(RA,DE,0));yt-=y0
    m=C[f"w{b}mpro"].values;ny,nx=I.shape[1:]
    x0=max(0,int(xt)-250);x1=int(xt)+250;ok=(x>x0+12)&(x<x1-12)&(y>12)&(y<ny-12)
    xy=np.c_[x,y];fl=10**(-.4*(m-22.5));iso=np.array([ (fl[(np.hypot(x-a,y-c)<5)].sum()/fl[i]-1)<.15 for i,(a,c) in enumerate(xy)])
    if b==1: print("tgt pix",xt,yt,"stars",ok.sum())
    par=np.where(np.arange(24)<2,np.arange(24)%2,np.arange(24)%2)  # epoch parity; check against PSF orientation
    # registration and flux scale per epoch against median image
    ref=np.median(I[2:],0);S=np.where(ok&iso&(m>8.5)&(m<13.2)&(np.hypot(x-xt,y-yt)>15))[0]
    J=[]
    for e in range(24):
        P=[]
        for i in S:
            s,_,_=stamp(I[e],x[i],y[i],4);r,_,_=stamp(ref,x[i],y[i],4)
            gy,gx=np.gradient(r);A=np.c_[r.ravel(),-gx.ravel(),-gy.ravel(),np.ones(r.size)];c=np.linalg.lstsq(A,s.ravel(),rcond=None)[0];P.append([c[0],c[1]/c[0],c[2]/c[0]])
        P=np.median(P,0);J.append(sh(I[e]/P[0],(-P[2],-P[1]),order=3));
        if b==2: print(e,round(2000+(M[e]-51544.5)/365.25,2),"scale %.3f dx %.3f dy %.3f"%tuple(P))
    J=np.array(J);yr=2000+(M-51544.5)/365.25
    res={}
    D=[];N=[]
    for p in(0,1):
        a=(par==p)&(yr<2016);l=(par==p)&(yr>2016.6);D.append(J[l].mean(0)-J[a].mean(0))
        # PSF from isolated stars
    d=np.mean(D,0)
    T=[]
    for i in np.where(ok&iso&(m>9)&(m<12.5))[0]:
        s,fx,fy=stamp(ref,x[i],y[i],9);s=sh(s,(-fy,-fx),order=3);bg=np.median(np.r_[s[0],s[-1],s[:,0],s[:,-1]]);s=s-bg;T.append(s/s[3:-3,3:-3].sum())
    psf=np.median(T,0);psf/=psf.sum();print("W",b,"psf stars",len(T),"ref stars",len(S))
    def model(fx,fy,r=4): 
        g=np.mgrid[-r:r+1,-r:r+1].astype(float);return map_coordinates(psf,[g[0]-fy+9,g[1]-fx+9],order=3)
    def loc(img,x,y,r=4,free=True):
        s,fx,fy=stamp(img,x,y,r)
        def f(p): return (p[0]*model(fx+p[1],fy+p[2])+p[3]-s).ravel()
        if not free:
            A=np.c_[model(fx,fy).ravel(),np.ones(s.size)];c=np.linalg.lstsq(A,s.ravel(),rcond=None)[0];return c[0],0,0
        c=np.linalg.lstsq(np.c_[model(fx,fy).ravel(),np.ones(s.size)],s.ravel(),rcond=None)[0]
        z=least_squares(f,[c[0],0.,0.,c[1]],x_scale=[abs(c[0])+1,1,1,1]).x;return z[0],z[1],z[2]
    f0=loc(ref,xt,yt);k=loc(d,xt,yt);kf=loc(d,xt,yt,free=False)[0];scale=2.75
    print(f"W{b} star flux {f0[0]:.0f} offset RA {-f0[1]*scale:.2f} Dec {f0[2]*scale:.2f}; excess {k[0]:.0f} ({k[0]/f0[0]:.3f}) forced {kf/f0[0]:.3f}, offset E {-k[1]*scale:.2f} N {k[2]*scale:.2f} arcsec")
    for p in(0,1): q=loc(D[p],xt,yt);print("  parity",p,"excess %.3f E %.2f N %.2f"%(q[0]/f0[0],-q[1]*scale,q[2]*scale))
    # control stars of like brightness
    c=np.where(ok&(abs(m-14.1)<.7)&(np.hypot(x-xt,y-yt)>12)&np.array([(fl[(np.hypot(x-a,y-g)<6)].sum()/fl[i]-1)<.4 for i,(a,g) in enumerate(xy)]))[0]
    fr=np.array([loc(d,x[i],y[i],free=False)[0]/loc(ref,x[i],y[i],free=False)[0] for i in c]);fabs=np.array([loc(d,x[i],y[i],free=False)[0] for i in c])
    print("  controls",len(c),"forced frac median %.3f, 1.48MAD %.3f, max |%.3f|, n>=target %d"%(np.median(fr),1.4826*np.median(abs(fr-np.median(fr))),abs(fr).max(),(fr>=kf/f0[0]).sum()))
    off=[]
    for i in c:
        dd=d.copy();ii,jj=int(round(x[i])),int(round(y[i]));dd[jj-6:jj+7,ii-6:ii+7]+=k[0]*model(x[i]-ii,y[i]-jj,6);q=loc(dd,x[i],y[i]);off.append(np.hypot(q[1],q[2])*scale)
    off=np.sort(off);print("  injected excess at %d stars: offset 50/68/90/95%% = %s arcsec"%(len(c),np.round(np.percentile(off,[50,68,90,95]),2)),"target",round(np.hypot(k[1],k[2])*scale,2))
    ep=[(round(yr[e],3),loc(J[e],xt,yt,free=False)[0]) for e in range(24)];cs=np.array([[loc(J[e],x[i],y[i],free=False)[0] for e in range(24)] for i in c]);cs=cs/np.median(cs,1)[:,None];zp=np.median(cs,0);sc=1.4826*np.median(abs(cs-zp),0)
    F=np.array([q[1] for q in ep])/zp;base=F[yr<2016].mean();print("  epoch rel flux",[(round(a,1),round(v/base,3)) for a,v in zip(yr,F)],"ctl scatter",round(np.median(sc),3))
    OUT[b]=dict(yr=yr.round(3).tolist(),f=(F/base).round(4).tolist(),s=sc.round(4).tolist(),flux=F.round(1).tolist())
    np.savez(f"diff_w{b}.npz",d=d,ref=ref,x=xt,y=yt)
json.dump(OUT,open("unwise_epochs.json","w"))
