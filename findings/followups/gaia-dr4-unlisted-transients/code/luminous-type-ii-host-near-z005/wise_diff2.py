import numpy as np,warnings,csv;warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
RA,DE=310.407861,-61.313679;cd=np.cos(np.radians(DE));PS=1.375;N=121
g=(np.arange(N)-N//2)*PS;XX,YY=np.meshgrid(-g,g);rr,dd=RA+XX/3600/cd,DE+YY/3600
def off(ra,de):return (ra-RA)*cd*3600,(de-DE)*3600
G=off(310.4124166,-61.3122103);S=off(310.4163286,-61.3108611)
BR=[(310.3794921,-61.3246573)]
rng=np.random.default_rng(1);res={};ims={}
for b,f0 in(('1',309.54e6),('2',171.787e6)):
    P=np.load(f'wise_w{b}.npy',allow_pickle=True);L=[]
    for m,im,u,hs,zp,xy in P:
        w=WCS(fits.Header.fromstring(hs));x,y=w.all_world2pix(rr,dd,0)
        ok=np.isfinite(im)&(u>0)&(u<5*np.nanmedian(u));iv=np.where(ok,im,np.nanmedian(im));k=f0*10**(-.4*zp)
        s=map_coordinates(iv,[y,x],order=3,cval=np.nan);q=map_coordinates(ok.astype(float),[y,x],order=1,cval=0);s[q<.95]=np.nan
        s-=np.nanmedian(s);L.append((m,s*k))
    ep=np.array([l[0] for l in L]);A=np.array([l[1] for l in L]);lab=np.zeros(len(ep),int)
    o=np.argsort(ep);n=0
    for i in range(1,len(o)):
        if ep[o[i]]-ep[o[i-1]]>60:n+=1
        lab[o[i]]=n
    C=[];M=[];NF=[]
    for e in range(n+1):
        a=A[lab==e];md=np.nanmedian(a,0);sd=1.48*np.nanmedian(abs(a-md),0);a=np.where(abs(a-md)>4*sd+1e-9,np.nan,a);C.append(np.nanmean(a,0));M.append(ep[lab==e].mean());NF.append((lab==e).sum())
    C=np.array(C);M=np.array(M);pre=M<57400;par=((M-55300)/182.625).round().astype(int)%2
    # PSF from bright star, averaged over all epochs, per parity
    def psf(img):
        ox,oy=off(*BR[0]);h=15;gg=(np.arange(-h,h+1))*PS;x2,y2=np.meshgrid(-gg,gg);cx=(ox+x2)/-PS+N//2;cy=(oy+y2)/PS+N//2
        return map_coordinates(np.nan_to_num(img),[cy,cx],order=3)
    PSF=[]
    for q in(0,1):
        p=psf(np.nanmean(C[par==q],0));Y,X=np.mgrid[-15:16,-15:16]*PS;r=np.hypot(X,Y);p-=np.median(p[r>18]);p[r>18]=0;PSF.append(p/p.sum())
    REF=[np.nanmean(C[pre&(par==q)],0) for q in(0,1)]
    def fit(D,ox,oy,p,full=False):
        cx=N//2-ox/PS;cy=N//2+oy/PS;xi,yi=int(round(cx)),int(round(cy));h=7
        st=D[yi-h:yi+h+1,xi-h:xi+h+1]
        if st.shape!=(15,15):return np.nan
        Y,X=np.mgrid[-h:h+1,-h:h+1];t=map_coordinates(p,[Y-(cy-yi)+15,X-(cx-xi)+15],order=3);k=np.isfinite(st)
        if k.mean()<.8:return np.nan
        MM=np.array([t[k],np.ones(k.sum())]).T;return np.linalg.lstsq(MM,st[k],rcond=None)[0][0]
    CK=[(310.3794921,-61.3246573,707,373),(310.3757793,-61.318249,214.6,105.1),(310.425,-61.32608,316.5,184.7),(310.42285,-61.29616,170.2,95.5),(310.3822761,-61.3053315,453.5,298.5)]
    for q in(0,1):
        m=np.nanmean(C[par==q],0);print('calib W'+b,'parity',q,[(round(float(fit(m,*off(c[0],c[1]),PSF[q])),0),c[1+int(b)]) for c in CK])
    # controls: ring around the galaxy at the same radius + blank field positions
    rad=np.hypot(*G);ctl=[]
    for a in np.arange(0,360,30):
        x,y=G[0]+rad*np.cos(np.radians(a)),G[1]+rad*np.sin(np.radians(a))
        if np.hypot(x,y)>9:ctl.append((x,y))
    blank=[(x,y) for x in(-55,-40,-25,25,40) for y in(-45,-30,30,45) if min(np.hypot(x-off(*c)[0],y-off(*c)[1]) for c in[(310.3794921,-61.3246573),(310.3757793,-61.318249),(310.3822761,-61.3053315),(310.425,-61.32608),(310.42285,-61.29616)])>16]
    print('W'+b,'psf fwhm check',(PSF[0]>PSF[0].max()/2).sum()**.5*2/np.sqrt(np.pi)*PS)
    for e in range(n+1):
        q=par[e];ref=REF[q]
        if pre[e]:
            k=pre&(par==q);k[e]=False;ref=np.nanmean(C[k],0) if k.any() else REF[1-q]
        D=C[e]-ref;f=fit(D,0,0,PSF[q]);c=np.array([fit(D,*x,PSF[q]) for x in ctl]);bl=np.array([fit(D,*x,PSF[q]) for x in blank])
        gal=fit(D,*G,PSF[q]);raw=fit(C[e],0,0,PSF[q]);er=1.48*np.nanmedian(abs(np.r_[c,bl]-np.nanmedian(np.r_[c,bl])));er=max(er,np.nanstd(bl)*.8)
        res[(b,e)]=(M[e],NF[e],f,er,np.nanmedian(c),np.nanstd(c),gal);ims[(b,e)]=D
        print(f"{b} {M[e]:.0f} {2000+(M[e]-51544.5)/365.25:.2f} n={NF[e]} pre={pre[e]} f={f:7.1f}+-{er:5.1f} uJy ring {np.nanmedian(c):6.1f} sd {np.nanstd(c):5.1f} blank sd {np.nanstd(bl):5.1f} nucleus {gal:6.1f}")
np.save('wise_res.npy',res,allow_pickle=True);np.save('wise_ims.npy',ims,allow_pickle=True)
