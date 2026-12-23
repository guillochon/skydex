"""Scene-model photometry of c5 on ground-based frames.
 D = a*(K x HST_2014) + plane + f*PSF(c5);  K = elliptical Moffat with free shift; HST_2014 contains c5 at its 2014-06-30 brightness, so
 flux(epoch) = F_2014 + f/a.  Same linear fit at (i) HST stars of 0.4-2.5 x c5 (constant-star control) and (ii) random positions.
 usage: scene.py TAG BAND file[:ext] ...   -> opt/TAG.jsonl"""
import warnings;warnings.filterwarnings('ignore')
import os
for v in('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ.setdefault(v,'1')
import sys,json,numpy as np,psutil
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import mad_std
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates,gaussian_filter,maximum_filter
from scipy.signal import fftconvolve
RA,DE=13.8001418,-37.7346935
RN,DN=13.8003166,-37.7348382  # red neighbour, itself variable
F14={'F606W':1.3367,'F814W':3.8197}
MIX={'i':{'F814W':1.},'I':{'F814W':1.},'z':{'F814W':1.},'r':{'F606W':.72,'F814W':.28},'V':{'F606W':1.}}
def hst(band):
    M=0
    for b,w in MIX[band].items():
        h=fits.open(f'hst/cut_{b}.fits')[0];M=M+w*np.nan_to_num(h.data.astype(float));W=WCS(h.header)
    bad=np.zeros(M.shape);yy,xx=np.mgrid[:M.shape[0],:M.shape[1]];bad[(xx>985)&(xx<1095)&(yy<1190)]=1
    M=np.where(bad>0,np.median(M),M)-np.median(M);return M,W,bad
def samp(M,Wm,W,x0,y0,n,ss):
    g=(np.arange(n*ss)+.5)/ss-.5;gx,gy=np.meshgrid(x0+g,y0+g);mx,my=Wm.all_world2pix(*W.all_pix2world(gx,gy,0),0)
    s=np.sqrt(abs(np.linalg.det(W.pixel_scale_matrix)))*3600;sub=s/ss;k=max(1,int(round(sub/.05)));o=(np.arange(k)-(k-1)/2)*(sub/.05/k);acc=0
    for a in o:
        for b in o: acc=acc+map_coordinates(M,[my+b,mx+a],order=1,mode='constant')
    return acc/k**2*(sub/.05)**2
def moff(n,ss,xc,yc,fw,be,e1,e2):
    y,x=np.mgrid[:n*ss,:n*ss];x=(x-xc)/ss;y=(y-yc)/ss;al=fw/(2*np.sqrt(2**(1/be)-1));u=(1+e1)*x+e2*y;v=e2*x+(1-e1)*y
    p=(1+(u*u+v*v)/al**2)**-be;return p/p.sum()
def bs(a,s): n=a.shape[0]//s;return a.reshape(n,s,n,s).sum((1,3))
def register(D,W,Mw,Wm,rad):
    """FFT shift between frame and seeing-blurred HST scene; needed because raw headers are off by arcseconds."""
    s=np.sqrt(abs(np.linalg.det(W.pixel_scale_matrix)))*3600;tx,ty=[float(v) for v in W.all_world2pix(RA,DE,0)];h=int(28/s);R=int(rad/s)
    x0,y0=int(round(tx)),int(round(ty));T=samp(Mw,Wm,W,x0-h,y0-h,2*h,1);T=gaussian_filter(T,.45/s);T=T-gaussian_filter(T,2.5/s);sd=T.std()*4;T=np.clip(T,-sd,sd)
    P=np.full((2*(h+R),)*2,np.nan);ya,xa=y0-h-R,x0-h-R;Y0,X0=max(0,ya),max(0,xa);sub=D[Y0:max(0,y0+h+R),X0:max(0,x0+h+R)];P[Y0-ya:Y0-ya+sub.shape[0],X0-xa:X0-xa+sub.shape[1]]=sub
    m=np.isfinite(P);P=np.where(m,P-np.nanmedian(P),0);P=P-gaussian_filter(P,2.5/s);sd=mad_std(P[m])*6;P=np.clip(P,-sd,sd)
    cc=fftconvolve(P,T[::-1,::-1],mode='valid');j=np.unravel_index(cc.argmax(),cc.shape);return j[1]-R,j[0]-R,cc.max()/mad_std(cc)
_H={}
def run(f,band,rad=8,half_as=13,save=None):
    f,_,ext=f.partition('::');h=fits.open(f);E=h[int(ext)] if ext else next(e for e in h if e.header.get('NAXIS')==2);H=E.header;D=E.data.astype(float);H0=h[0].header
    W=WCS(H)
    dq='dq/'+os.path.basename(f).replace('.fits','')+'.fits'
    if os.path.exists(dq):
        q_=next(e for e in fits.open(dq) if e.header.get('NAXIS')==2).data;assert q_.shape==D.shape;D=np.where(q_>0,np.nan,D)
    if band not in _H:_H[band]=hst(band)
    M,Wm,bad=_H[band];sx,sy,q=register(D,W,M,Wm,rad)
    W.wcs.crpix=W.wcs.crpix+np.array([sx,sy]);s=np.sqrt(abs(np.linalg.det(W.pixel_scale_matrix)))*3600
    tx,ty=[float(v) for v in W.all_world2pix(RA,DE,0)];ha=int(half_as/s);n=2*ha;x0,y0=int(round(tx))-ha,int(round(ty))-ha
    S=np.full((n,n),np.nan);Y,X=max(0,y0),max(0,x0);sub=D[Y:max(0,y0+n),X:max(0,x0+n)]
    if sub.size==0:return dict(file=os.path.basename(f),err='off')
    S[Y-y0:Y-y0+sub.shape[0],X-x0:X-x0+sub.shape[1]]=sub;ss=max(3,int(np.ceil(s/.08)))
    pad=int(3/s);nb=n+2*pad;big=samp(M,Wm,W,x0-pad,y0-pad,nb,ss);B=bs(samp(bad,Wm,W,x0,y0,n,1),1)>.02
    good=np.isfinite(S)&~B&(S!=0)
    c0=ha
    if good[(lambda j:np.hypot(*j)*s<1.1)(np.mgrid[-ha:n-ha,-ha:n-ha])].mean()<.7:return dict(file=os.path.basename(f),err='bad core')
    S=S-np.median(S[good]);yy,xx=np.mgrid[:n,:n];nk=2*int(3/s)+1
    pl=[np.ones((n,n)),(xx-ha)/ha,(yy-ha)/ha,((xx-ha)/ha)**2,((yy-ha)/ha)**2,(xx-ha)*(yy-ha)/ha**2]
    def cols(p):
        k=moff(nk,ss,(nk*ss-1)/2+p[0]*ss,(nk*ss-1)/2+p[1]*ss,*p[2:]);return [bs(fftconvolve(big,k,mode='same'),ss)[pad:-pad,pad:-pad]]+pl
    keep=np.hypot(xx-(tx-x0),yy-(ty-y0))*s<1.6
    w=np.ones(good.sum())
    def res(p):
        A=np.array([c[good] for c in cols(p)]).T;c=np.linalg.lstsq(A*w[:,None],S[good]*w,rcond=None)[0];return (S[good]-A@c)*w
    p=np.array([0,0,.9/s,3.,0,0])
    for it in range(3):
        p=least_squares(res,p,bounds=([-4,-4,.35/s,1.6,-.3,-.3],[4,4,3/s,8,.3,.3]),x_scale=[.2,.2,.3,.5,.05,.05],diff_step=2e-3,max_nfev=25).x
        w=np.ones(good.sum());r=res(p);w=(abs(r)<5*mad_std(r)).astype(float);w[keep[good]]=1
    C=cols(p);A=np.array([c[good] for c in C]).T*w[:,None];Q,_=np.linalg.qr(A);y=S[good]*w;y=y-Q@(Q.T@y);coef=np.linalg.lstsq(A,S[good]*w,rcond=None)[0];a=coef[0]
    def at(x,yv,full=False):
        P=bs(moff(n,ss,(x-x0+.5+p[0])*ss-.5,(yv-y0+.5+p[1])*ss-.5,*p[2:]),ss);v=P[good]*w;v=v-Q@(Q.T@v);d=v@v;return (v@y)/d/a,(1/np.sqrt(d))/a
    nx,ny=[float(v) for v in W.all_world2pix(RN,DN,0)];ox,oy=nx-tx,ny-ty
    def pair(x,yv):
        V=[]
        for X_,Y_ in((x,yv),(x+ox,yv+oy)):
            P=bs(moff(n,ss,(X_-x0+.5+p[0])*ss-.5,(Y_-y0+.5+p[1])*ss-.5,*p[2:]),ss);v=P[good]*w;V.append(v-Q@(Q.T@v))
        V=np.array(V);return np.linalg.solve(V@V.T,V@y)/a
    f0,_=at(tx,ty);sg=mad_std(y);_,u=at(tx,ty);formal=sg*u
    rng=np.random.default_rng(5);bl=[];pb=[];pc=pair(tx,ty)
    m=6+0*n
    while len(bl)<150:
        cx,cy=rng.uniform(5,n-5,2)
        if np.hypot(cx-(tx-x0),cy-(ty-y0))*s<1.5 or not good[int(cy)-3:int(cy)+4,int(cx)-3:int(cx)+4].all():continue
        bl.append(at(cx+x0,cy+y0)[0])
        if len(pb)<150:pb.append(pair(cx+x0,cy+y0))
    st=[]
    for r in STARS:
        cx,cy=[float(v) for v in W.all_world2pix(r[0],r[1],0)];cx-=x0;cy-=y0
        if not(5<cx<n-5 and 5<cy<n-5) or not good[int(cy)-3:int(cy)+4,int(cx)-3:int(cx)+4].all():st.append(None);continue
        st.append(round(at(cx+x0,cy+y0)[0],4))
    F=sum(w_*F14[b] for b,w_ in MIX[band].items());bl=np.array(bl);sb=1.4826*np.median(abs(bl-np.median(bl)))
    K=H0 if 'MJD-OBS' in H0 else H
    o=dict(file=os.path.basename(f),gfrac=float(good.mean()),edge=float(min(tx,ty,D.shape[1]-1-tx,D.shape[0]-1-ty)),band=band,mjd=K.get('MJD-OBS'),exp=H0.get('EXPTIME',H.get('EXPTIME')),fwhm=round(p[2]*s,2),reg=[int(sx),int(sy),round(float(q),1)],a=float(a),f=float(f0),formal=float(formal),blank=float(sb),blankmed=float(np.median(bl)),F2014=F,now=float(F+f0),pair=[float(v) for v in pc],pair_ctl=[[round(float(u),4) for u in v] for v in pb],stars=st)
    if save:
        PP=bs(moff(n,ss,(tx-x0+.5+p[0])*ss-.5,(ty-y0+.5+p[1])*ss-.5,*p[2:]),ss);mod=sum(c*k for c,k in zip(coef,C));np.savez_compressed(save,S=S/a,mod=mod/a,psf=PP,good=good,s=s,F=F)
    return o
cat=np.genfromtxt('../findings/code/ngc300-c5-fading-source/jwst-native/reference_catalogues/dolphot-c5-2379.csv',delimiter=',',names=True)
v=cat['ACS_F814W_AB'];sel=(v>21.4)&(v<23.6)&(cat['sep']>1.5)&(cat['sep']<12);STARS=np.c_[cat['ra'],cat['dec'],v,cat['ACS_F606W_AB']][sel]
if __name__=='__main__':
    tag,band=sys.argv[1:3];rad=float(os.environ.get('RAD','8'))
    with open(f'{os.environ.get("OUT","opt")}/{tag}.jsonl','w') as fh:
        for f in sys.argv[3:]:
            try:o=run(f,band,rad,save=f'{os.environ.get("OUT","opt")}/{tag}_{os.path.basename(f)[:30]}.npz' if os.environ.get('SAVE') else None)
            except Exception as e:o=dict(file=f,err=repr(e)[:150])
            fh.write(json.dumps(o)+'\n');fh.flush()
            print(o.get('file'),o.get('err') or 'mjd %.2f fwhm %.2f reg %s now %.2f +- %.2f(blank) %.2f(formal) blankmed %.2f starMAD %.2f'%(o['mjd'],o['fwhm'],o['reg'],o['now'],o['blank'],o['formal'],o['blankmed'],mad_std([z for z in o['stars'] if z is not None])),flush=True)
