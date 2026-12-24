"""Inject constant and moving fakes (target flux, synthetic CaT spectrum) next to bright stars; re-extract with the stored PSF of variant A."""
import os; os.environ['RP']='16'
from muse_ext import *
import muse_rv as mr
from pm import bjd
base=np.loadtxt('muse/mine_bjd.txt'); P0=1.20739
def places():
    S,I=cat(); b=S[S[:,2]<15.2]; rng=np.random.default_rng(3); o=[]
    import itertools
    for _ in range(40000):
        c=b[rng.integers(len(b))]; r=rng.uniform(1.1,1.8);a=rng.uniform(0,6.283); x,y=c[0]+r*np.cos(a),c[1]+r*np.sin(a)
        if np.hypot(x,y)>4.2 or np.hypot(x,y)<1.0: continue
        dd=np.sort(np.hypot(S[:,0]-x,S[:,1]-y)); 
        if dd[0]<.40 or dd[0]>.62: continue
        if any(np.hypot(x-q[0],y-q[1])<1.0 for q in o): continue
        o.append((x,y)); 
        if len(o)==12: break
    return np.array(o)
def go(a):
    k,f=a; t=f[5:14]; Z=np.load(f'muse/extA_{t}.npz'); S,I=Z['S'],Z['I']; p=Z['p']; pl=places(); n=len(pl); tb=base[np.argmin(np.abs(base[:,0]-float(t))),0]
    h=fits.open(f); d=h[1].data.astype(float); st=h[2].data.astype(float); hd=h[1].header;W=WCS(hd).celestial; ny,nx=d.shape[1:]; lam=Z['lam']
    allS=np.r_[S,np.c_[pl,np.full(n,17.7)]]; px,py=W.all_world2pix(R0+allS[:,0]/3600/np.cos(np.radians(D0)),D0+allS[:,1]/3600,0); yy,xx=np.mgrid[:ny,:nx]
    dx,dy,al,b,q,th=p; ct,s=np.cos(th),np.sin(th)
    def psf(m,dl=0):
        X=xx[m][:,None]-px-dx;Y=yy[m][:,None]-py-dy; u=X*ct+Y*s;v=-X*s+Y*ct; return moff((u*q)**2+(v/q)**2,np.sqrt(al*al+.12)*(1+dl),b)
    ok=np.isfinite(d).mean(0)>.9; cx,cy=W.all_world2pix(R0,D0,0); ok&=np.hypot(xx-cx-dx,yy-cy-dy)<30
    PP=psf(ok); fl=36000. ; out=[]
    lab=mr.SY['05800-3.50']; vt=[]
    D=np.where(np.isfinite(d[:,ok]),d[:,ok],np.nanmedian(d[:,ok],0)); Pin=psf(ok,.03)   # 3% PSF-width mismatch
    for i in range(n):
        v=-75.+(100*np.cos(2*np.pi*((tb-58000)/P0)+i*1.1) if (i%2==k) else 0); vt.append(v); sp=np.interp(lam/(1+v/mr.C),mr.G,lab); sp/=np.median(sp); D=D+fl*sp[:,None]*Pin[:,len(S)+i][None]
    im=np.median(D,0); A=np.c_[PP,np.ones(ok.sum()),(xx/nx)[ok],(yy/ny)[ok]]; w=1/(np.nanmedian(st[:,ok],0)+(.01*im)**2); C=np.linalg.inv((A.T*w)@A); X=C@(A.T*w)@D.T; er=np.sqrt(np.diag(C)[:,None]*np.nanmedian(st[:,ok]/np.nanmedian(st[:,ok],0),1)[None])
    r=[mr.rv(lam,X[len(S)+i],er[len(S)+i],'05800-3.50') for i in range(n)]
    return k,tb,vt,[x[0] for x in r],[x[1] for x in r]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as PE
    print(len(places())); fs=[f for f in sorted(glob.glob('muse/*_cat.fits')) if f[5:14] not in('58280.176','58316.100','58653.073')]
    with PE(3) as ex: R=list(ex.map(go,[(k,f) for k in(0,1) for f in fs]))
    from pm import ls
    res=[]
    for k in(0,1):
        q=[r for r in R if r[0]==k]; t=np.array([r[1] for r in q]);vt=np.array([r[2] for r in q]);v=np.array([r[3] for r in q],float);e=np.array([r[4] for r in q],float)
        for i in range(vt.shape[1]):
            g=np.isfinite(v[:,i])&(e[:,i]<27); 
            if g.sum()<8: print(i,'few',g.sum());continue
            K=ls(t[g],v[g,i],np.hypot(e[g,i],22),np.array([1/P0]))[0]; b=np.polyfit(vt[g,i],v[g,i],1)[0] if i%2==k else np.nan
            res.append((i%2==k,np.std(v[g,i]),b)); print('moving' if i%2==k else 'const ',i,'n',g.sum(),'rms %.0f true rms %.0f slope %.2f  med err %.0f  rms(rec-true) %.0f  K fit %.0f'%(np.std(v[g,i]),np.std(vt[g,i]),b,np.median(e[g,i]),np.std((v-vt)[g,i]),K[1]))
    np.save('muse/inj.npy',np.array(res,float))
