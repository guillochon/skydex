import warnings;warnings.simplefilter('ignore')
import numpy as np,json,csv,glob,sys
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
R0,D0=255.30504376,-30.11408185
def cat():
    d=json.load(open('hst/hsc.json'));n=[i['name'] for i in d['info']];A=np.array(d['data'],dtype=object)
    g=lambda k:np.array([np.nan if (v is None or v==-999) else float(v) for v in A[:,n.index(k)]])
    ra,de,r,b=g('MatchRA'),g('MatchDec'),g('A_F625W'),g('A_F435W'); r=np.where(np.isfinite(r),r,b-1.2)
    x=(ra-R0)*np.cos(np.radians(D0))*3600;y=(de-D0)*3600; ok=np.isfinite(r)&(np.hypot(x,y)<6.2)&(r<FL); H=np.c_[x,y,r][ok]; ids=g('MatchID')[ok]
    G=[]
    for c in csv.DictReader(open('hst/gaia.csv')):
        x=(float(c['ra'])-R0)*np.cos(np.radians(D0))*3600; y=(float(c['dec'])-D0)*3600; m=float(c['phot_g_mean_mag'] or 99)
        if np.hypot(x,y)<6.2 and m<17.2: G.append([x,y,m-.2])
    G=np.array(G); G[:,:2]-=np.array([-.005,-.003])*4  # to about the HSC epoch
    keep=np.ones(len(H),bool); add=[]
    for g_ in G:
        dd=np.hypot(H[:,0]-g_[0],H[:,1]-g_[1]); j=np.where((dd<.3)&keep)[0]
        near=[k for k in j if H[k,2]<g_[2]+1.0]
        if near: continue
        keep[(dd<.35)]=False; add.append(g_)
    S=np.r_[H[keep],np.array(add).reshape(-1,3)]; I=np.r_[ids[keep],-np.arange(1,len(add)+1)]
    # merge pairs closer than 0.15"
    o=np.argsort(S[:,2]);S=S[o];I=I[o]; use=np.ones(len(S),bool)
    for i in range(len(S)):
        if use[i]: 
            dd=np.hypot(S[:,0]-S[i,0],S[:,1]-S[i,1]); L=np.arange(len(S))>i; pr=S[:,2]>S[i,2]+2.5; use&=~(((dd<PR)|((dd<.6)&pr))&L&(I!=62953965))
    return S[use],I[use]
def moff(r2,a,b): return (b-1)/np.pi/a**2*(1+r2/a**2)**-b
OV=None
import os
FL=float(os.environ.get('FL','19.3'));RP=float(os.environ.get('RP','25'));PR=float(os.environ.get('PR','.33'));TAG=os.environ.get('TAG','')
def extract(f,band='cat'):
    S,I=cat(); h=fits.open(f); d=h[1].data.astype(float); st=h[2].data.astype(float) if len(h)>2 and h[2].data is not None else np.ones_like(d); hd=h[1].header; W=WCS(hd).celestial
    ny,nx=d.shape[1:]; lam=hd['CRVAL3']+(np.arange(d.shape[0])+1-hd['CRPIX3'])*hd['CD3_3']
    ra=R0+S[:,0]/3600/np.cos(np.radians(D0));de=D0+S[:,1]/3600; px,py=W.all_world2pix(ra,de,0)
    if band=='cat': c=((lam>8400)&(lam<8480))|((lam>8580)&(lam<8640))|((lam>8700)&(lam<8780))
    else: c=(lam>lam[0]+10)&(lam<lam[-1]-10)
    img=np.nanmedian(d[c],0); im=np.where(np.isfinite(img),img,0); ok=np.isfinite(img)&(np.isfinite(d).mean(0)>.9)
    yy,xx=np.mgrid[:ny,:nx]; cx,cy=W.all_world2pix(R0,D0,0); ALL=ok.copy(); ok=ok&(np.hypot(xx-cx,yy-cy)<40)
    def psf(p,sel=slice(None)):
        dx,dy,a,b,q,th=p; ct,s=np.cos(th),np.sin(th); X=xx[...,None]-px[sel]-dx;Y=yy[...,None]-py[sel]-dy; u=X*ct+Y*s;v=-X*s+Y*ct
        r=0
        return moff((u*q)**2+(v/q)**2,np.sqrt(a*a+.12),b)
    bs=np.where(((S[:,2]<18.6)&(np.hypot(S[:,0],S[:,1])<RP*.2+1.5))|(I==62953965))[0]
    # coarse offset by cross-correlation with a model image
    from scipy.signal import fftconvolve
    mod0=np.zeros((ny,nx)); fl=10**(-.4*(S[:,2]-15)); 
    P0=psf([0,0,2.4,2.5,1,0]); mod0=P0@fl
    k=np.log(np.clip(im,np.nanpercentile(im,1)+1,None)); k=np.where(ok,k-np.median(k[ok]),0); q=np.log(mod0+1e-3);q=q-np.median(q); cc=fftconvolve(k,q[::-1,::-1],'same'); s0=cc[ny//2-20:ny//2+21,nx//2-20:nx//2+21]; j=np.unravel_index(np.argmax(s0),s0.shape); dy0=j[0]-20+(ny//2-(ny-1)//2)*1;dx0=j[1]-20+(nx//2-(nx-1)//2)*1
    if OV is not None: dx0,dy0=OV[0]/.2,OV[1]/.2
    ok=ALL&(np.hypot(xx-cx-dx0,yy-cy-dy0)<RP); best=None
    sgm=np.sqrt(np.clip(im,1,None)*.02**2*np.clip(im,1,None)+np.nanmedian(st[c],0)/c.sum()*1.5+1)
    def psfo(p):
        dx,dy,a,b,q,th=p; ct,s=np.cos(th),np.sin(th); X=xx[ok][:,None]-px[bs]-dx;Y=yy[ok][:,None]-py[bs]-dy; u=X*ct+Y*s;v=-X*s+Y*ct
        return moff((u*q)**2+(v/q)**2,np.sqrt(a*a+.12),b)
    def res(p,full=0):
        P=psfo(p); A=np.c_[P,np.ones(ok.sum()),(xx/nx)[ok],(yy/ny)[ok]]/sgm[ok,None]; b=im[ok]/sgm[ok]; M=A.T@A; M[np.diag_indices(len(M))]*=1+1e-7; co=np.linalg.solve(M,A.T@b); r=b-A@co
        return (r,co,A) if full else np.clip(r,-30,30)
    for sx in((0,0),(-1,0),(1,0),(0,1),(0,-1)):
        try: r=least_squares(res,[dx0+sx[0],dy0+sx[1],2.2,2.5,1.,.3],bounds=([-25,-25,.9,1.3,.8,-2],[25,25,7,8,1.25,3.5]),x_scale=[.3,.3,.5,.5,.05,.5],loss='soft_l1',f_scale=2,max_nfev=9)
        except Exception as e: continue
        if best is None or r.cost<best.cost*.98: best=r
        if best.cost/ok.sum()<400: break
    p=best.x; q_=slice(None); P=psf(p); A=np.c_[P[ok],np.ones(ok.sum()),(xx/nx)[ok],(yy/ny)[ok]]
    D=np.where(np.isfinite(d[:,ok]),d[:,ok],im[ok]); V_=np.nanmedian(st[:,ok],0)+(.01*im[ok])**2; w=1/np.clip(V_,1e-3,None)
    M=(A.T*w)@A; C=np.linalg.inv(M); X=(C@(A.T*w)@D.T); 
    lv=np.nanmedian(st[:,ok]/np.nanmedian(st[:,ok],0),1); er=np.sqrt(np.diag(C)[:,None]*lv[None])
    return lam,X[:len(S)],er[:len(S)],S,I,p,best.cost/ok.sum()
OVS={'57135.297':(0,-1.8),'58280.176':(1.4,-2.4),'58316.100':(1.4,-2.4),'58653.073':(1.4,-2.2)}
def job(f):
    global OV; OV=OVS.get(f[5:14])
    try:
        lam,X,er,S,I,p,c=extract(f); t=f[5:14]; np.savez(f'muse/ext{TAG}_{t}.npz',lam=lam,X=X.astype('f4'),e=er.astype('f4'),S=S,I=I,p=p); j=list(I).index(62953965); a,b=p[2],p[3]
        return t,'off %.2f %.2f fwhm %.2f" beta %.2f q %.2f cost %.2f'%(p[0]*.2,p[1]*.2,2*a*np.sqrt(2**(1/b)-1)*.2,b,p[4],c),'target flux %.0f sn %.0f'%(np.median(X[j]),np.median(X[j]/er[j])),len(S)
    except Exception as e: import traceback; return f,traceback.format_exc()[-400:]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as PE
    fs=sorted(glob.glob('muse/*_cat.fits')); fs=[f for f in fs if f[5:14] in OVS] if sys.argv[1]=='ov' else fs[int(sys.argv[1]):int(sys.argv[2])]
    with PE(int(os.environ.get("NW","3"))) as ex:
        for r in ex.map(job,fs): print(*r,flush=True)
