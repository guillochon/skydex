"""Image-level search of one DASCH cutout (see run()): blind registration to Gaia, matched filter,
depth from real isolated stars, threshold from blank control positions."""
import numpy as np, warnings, sys, glob, os, json
from astropy.io import fits
from astropy.table import Table
from scipy.ndimage import gaussian_filter, uniform_filter, map_coordinates
from scipy.spatial import cKDTree
warnings.filterwarnings('ignore')
PX=1.44; RA0,DE0=229.46953907,-61.95451675; HERE=os.path.dirname(os.path.abspath(__file__))
t=Table.read(HERE+'/gaia/fieldB.ecsv')
f=lambda c:np.asarray(t[c].filled(0) if hasattr(t[c],'filled') else t[c],float)
def proj(ra,de):
    d=np.radians(DE0);a=np.radians(ra-RA0);b=np.radians(de);c=np.sin(d)*np.sin(b)+np.cos(d)*np.cos(b)*np.cos(a)
    return -np.degrees(np.cos(b)*np.sin(a)/c)*3600/PX+417, np.degrees((np.cos(d)*np.sin(b)-np.sin(d)*np.cos(b)*np.cos(a))/c)*3600/PX+417
ra,de,pra,pde,B=f('ra'),f('dec'),np.nan_to_num(f('pmra')),np.nan_to_num(f('pmdec')),f('B')
SIG=[1.0,1.5,2.2,3.2,4.6]; N=835
rng=np.random.default_rng(1929)
CTRL=None
def controls(X,Y):
    """blank positions with the target's degree of isolation: no B<15.5 within 32", none <17 within 15" """
    global CTRL
    if CTRL is None:
        b=B<15.5; tb=cKDTree(np.c_[X[b],Y[b]]); m=B<17; tm=cKDTree(np.c_[X[m],Y[m]]); br=B<11; tr=cKDTree(np.c_[X[br],Y[br]])
        out=[]
        while len(out)<400:
            q=rng.uniform(60,N-60,2)
            if np.hypot(*(q-417))<40 or tb.query(q)[0]<32/PX or tm.query(q)[0]<15/PX or tr.query(q)[0]<100/PX: continue
            if out and np.min(np.hypot(*(np.array(out)-q).T))<12: continue
            out.append(q)
        CTRL=np.array(out)
    return CTRL
def dog(z,w,s):
    a=gaussian_filter(z*w,s)/np.maximum(gaussian_filter(w,s),1e-3); b=gaussian_filter(z*w,2.5*s)/np.maximum(gaussian_filter(w,2.5*s),1e-3); return (a-b)
def nrm(z): 
    return (z-np.median(z))/(1.4826*np.median(abs(z-np.median(z)))+1e-9)
def run(fn):
    return _run(fn,False)
def _run(fn,coarse):
    h=fits.open(fn)[0]; z=h.data.astype(float); mjd=h.header.get('MJD-OBS',np.nan); yr=2000+(mjd-51544.5)/365.25
    o=dict(file=os.path.basename(fn)[:-5],mjd=mjd,exptime=h.header.get('EXPTIME',0))
    w=(np.isfinite(z)&(z!=0)).astype(float); o['cover']=float(w.mean()); o['target_covered']=bool(w[402:433,402:433].mean()>.95)
    if o['cover']<.25 or not o['target_covered']: o['status']='no_coverage'; return o
    z=np.where(w>0,z,0); med=np.median(z[w>0]); z=np.where(w>0,z-med,0)
    dy=yr-2016; X0,Y0=proj(ra+pra*dy/3.6e6/np.cos(np.radians(DE0)),de+pde*dy/3.6e6)
    ctrl=controls(*proj(ra+pra*(-86.)/3.6e6/np.cos(np.radians(DE0)),de+pde*(-86.)/3.6e6))  # fixed epoch 1930, so positions are identical for every plate
    inn=(X0>-150)&(X0<N+150)&(Y0>-150)&(Y0<N+150)
    M=1152; best=None
    for lim in ((11.5,12.5,13.5) if coarse else (12.5,14.0,15.3)):
        k=inn&(B<lim); cat=np.zeros((M,M)); np.add.at(cat,(np.round(Y0[k]+150).astype(int),np.round(X0[k]+150).astype(int)),np.clip(lim+.5-B[k],0,3))
        for s in ((6.,10.,15.) if coarse else (1.5,3.2)):
            p=np.zeros((M,M)); q=nrm(dog(z,w,s)); q=np.clip(q,-3,8)*w; p[150:150+N,150:150+N]=q
            c=dog(cat,np.ones_like(cat),max(s,2)); cc=np.fft.irfft2(np.fft.rfft2(p)*np.conj(np.fft.rfft2(c)),s=(M,M))
            cc=np.fft.fftshift(cc)[M//2-140:M//2+141,M//2-140:M//2+141]; n=nrm(cc); ex=int(max(12,4.7*s))
            # penalise nothing: blind to the prior solution
            near=n.copy()
            if coarse: near[:115]=-9;near[166:]=-9;near[:,:115]=-9;near[:,166:]=-9   # rescue mode trusts the DASCH solution to 36 arcsec
            j=np.unravel_index(near.argmax(),n.shape); v=n[j]; far=n.copy(); far[max(0,j[0]-ex):j[0]+ex+1,max(0,j[1]-ex):j[1]+ex+1]=-9
            r=(v-far.max(),v,j[1]-140,j[0]-140,lim,s)
            if coarse and s>=10: r=(r[0],r[1],0,0,lim,s)
            if best is None or r[0]>best[0]: best=r
        if best[0]>15: break
    o.update(reg_margin=float(best[0]),reg_peak=float(best[1]),dx=int(best[2]),dy=int(best[3]))
    if best[0]<(1.5 if coarse else 3): o['status']='unregistered'; return o
    X,Y=X0+best[2],Y0+best[3]
    # local refinement: affine from star centroids in smoothed map
    s=best[5]; D=nrm(dog(z,w,s)); k=np.where((B<best[4]+.7)&(X>15)&(X<N-15)&(Y>15)&(Y<N-15))[0]
    tr=cKDTree(np.c_[X0[B<16],Y0[B<16]]); A=None
    TX,TY=417.+best[2],417.+best[3]; CX,CY=ctrl[:,0]+best[2],ctrl[:,1]+best[3]
    for rad in ((14,8) if coarse else (6,4)):
        r=int(rad); pts=[]
        for i in k:
            xi,yi=int(round(X[i])),int(round(Y[i])); 
            if not(r<xi<N-r-1 and r<yi<N-r-1): continue
            c=D[yi-r:yi+r+1,xi-r:xi+r+1]; j=np.unravel_index(c.argmax(),c.shape)
            if c[j]<5: continue
            yy,xx=np.mgrid[-r:r+1,-r:r+1]; m=c>c[j]*.5; m&=np.hypot(yy-(j[0]-r),xx-(j[1]-r))<=r; pts.append((X[i],Y[i],xi+(xx*c*m).sum()/(c*m).sum()-X[i],yi+(yy*c*m).sum()/(c*m).sum()-Y[i]))
        if len(pts)<8: break
        p=np.array(pts); G=np.c_[np.ones(len(p)),(p[:,:2]-417)/400]; ww=np.ones(len(p))
        if len(p)<16: G=G[:,:1]
        for _ in range(12):
            c=np.linalg.lstsq(G*ww[:,None],p[:,2:]*ww[:,None],rcond=None)[0]; e=p[:,2:]-G@c; ww=1/(1+(np.hypot(*e.T)/1.0)**2)
        ap=lambda x,y:(np.c_[np.ones(np.size(x)),(np.ravel(x)-417)/400,(np.ravel(y)-417)/400][:,:len(c)]@c).T
        for nm in ('S','C','T'):
            if nm=='S': d=ap(X,Y); X=X+d[0];Y=Y+d[1]
            elif nm=='C': d=ap(CX,CY); CX=CX+d[0];CY=CY+d[1]
            else: d=ap(TX,TY); TX=float(TX+d[0][0]);TY=float(TY+d[1][0])
        o['reg_rms_as']=float(np.sqrt(np.median((e**2).sum(1)))*PX); o['reg_n']=len(p)
    o['tx'],o['ty']=TX,TY
    if not(20<TX<N-20 and 20<TY<N-20) or w[int(TY)-12:int(TY)+13,int(TX)-12:int(TX)+13].mean()<.95: o['status']='no_coverage'; return o
    # isolated comparison stars (no star brighter than B+2 within 25")
    iso=[]
    k=np.where((B<16.6)&(X>25)&(X<N-25)&(Y>25)&(Y<N-25))[0]; allk=np.where(B<18.6)[0]; ta=cKDTree(np.c_[X0[allk],Y0[allk]])
    for i in k:
        nb=[allk[j] for j in ta.query_ball_point((X0[i],Y0[i]),(60 if coarse else 25)/PX) if allk[j]!=i]
        if all(B[j]>B[i]+(1 if coarse else 2) for j in nb): iso.append(i)
    iso=np.array(iso); iso=iso[w[np.round(Y[iso]).astype(int),np.round(X[iso]).astype(int)]>0]
    res=[]
    def peak(D,x,y,r):
        x=np.atleast_1d(x);y=np.atleast_1d(y); g=np.arange(-r,r+.1,.5); gx,gy=np.meshgrid(g,g); m=np.hypot(gx,gy)<=r
        v=map_coordinates(D,[(y[:,None]+gy[m]),(x[:,None]+gx[m])],order=1,mode='nearest'); j=v.argmax(1)
        return v.max(1),gx[m][j],gy[m][j]
    ing=(CX>25)&(CX<N-25)&(CY>25)&(CY<N-25); ing[ing]=w[np.round(CY[ing]).astype(int),np.round(CX[ing]).astype(int)]>0
    if ing.sum()<100 or len(iso)<8: o['status']='few_references'; return o
    rad=max(2.5,min(12. if coarse else 6.,2.5*o.get('reg_rms_as',4)/PX)); o['search_radius_as']=rad*PX
    for s in ([4.6,7.0,11.,16.] if coarse else SIG):
        D=dog(z,w,s); D=nrm(D) if coarse else nrm(D)/np.sqrt(np.maximum(uniform_filter((np.clip(nrm(D),-3,3))**2,121),.05))
        c=peak(D,CX[ing],CY[ing],rad)[0]; thr=np.percentile(c,99.5); v,_,_=peak(D,X[iso],Y[iso],rad); det=v>thr
        # depth: faintest B where >=90% of the isolated real stars that bright (cumulative window) are above threshold
        od=np.argsort(B[iso]); bb=B[iso][od]; dd=det[od]; m90=np.nan
        L=np.array([len(bb)>0]); best_ll=-1e9
        g=np.arange(8.5,17.01,.1)
        for m50 in g:
            for wd in (.15,.3,.5):
                q=np.clip(.98/(1+np.exp((bb-m50)/wd))+.005,1e-3,1-1e-3); ll=np.where(dd,np.log(q),np.log(1-q)).sum()
                if ll>best_ll: best_ll=ll; m90=m50-2.2*wd; mm=(m50,wd)
        res.append((m90,s,thr,mm,D,det.sum(),c,v))
    m90,s,thr,mm,D,nd,c,v=max(res,key=lambda r:r[0])
    a,gx,gy=peak(D,TX,TY,rad); 
    o.update(status='ok',m90=float(m90),m50=float(mm[0]),wd=mm[1],sigma=s,thr=float(thr),n_iso=len(iso),n_det=int(nd),stat=float(a[0]),off_E=float(-gx[0]*PX),off_N=float(gy[0]*PX),ctrl_rank=float((c>=a[0]).mean()),ctrl_max=float(c.max()),ctrl_n=int(ing.sum()))
    o['stars']=[[round(float(B[i]),2),round(float(x),2)] for i,x in zip(iso,v)]
    o['ctrl']=[[int(j),round(float(x),2)] for j,x in zip(np.where(ing)[0],c) if x>.8*thr]
    o['cand']=bool(a[0]>thr)
    # equivalent B from the calibration curve
    vv=np.sort(v)[::-1]; o['B_eq']=float(np.interp(-a[0],-np.maximum.accumulate(np.array([np.median(v[od][max(0,i-4):i+5]) for i in range(len(od))])[::-1])[::-1],bb)) if a[0]>thr else None
    return o
if __name__=='__main__':
    for fn in sys.argv[1:]:
        for g in glob.glob(fn):
            r=run(g); r.pop('ctrl',None); r.pop('stars',None); print({k:(round(v,2) if isinstance(v,float) else v) for k,v in r.items()})
