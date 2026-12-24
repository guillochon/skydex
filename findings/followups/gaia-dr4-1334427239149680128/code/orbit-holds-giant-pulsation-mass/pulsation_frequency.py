"""Needs TESScut cutouts: tess/s<sector>.zip for the target and tess/cal/<KIC>_<sector>.zip plus tess/cal/cal.csv for calibrators.
nu_max of a red giant from TESS cutouts: one Gaussian-process model per sector (granulation + oscillation hump + white noise),
with background, pointing and per-orbit offset/slope terms marginalised. Same code for the target and for Kepler calibrators."""
import numpy as np,sys,glob,pandas as pd,zipfile,io,warnings
from astropy.io import fits
from astropy.wcs import WCS
warnings.filterwarnings("ignore")
from scipy.optimize import minimize;from scipy.linalg import cholesky,solve_triangular
def lc(z,ra=257.573088,de=32.851431,rap=2.6):
    Z=zipfile.ZipFile(z);h=fits.open(io.BytesIO(Z.read([n for n in Z.namelist() if n.endswith('fits')][0])));d=h[1].data;t=d['TIME'];F=d['FLUX'].astype(float);q=d['QUALITY'];w=WCS(h[2].header);x,y=w.all_world2pix([[ra,de]],0)[0]
    k=((q&~4096)==0)&np.isfinite(t)&np.isfinite(F).all((1,2));t,F=t[k],F[k];yy,xx=np.mgrid[:F.shape[1],:F.shape[2]];r=np.hypot(xx-x,yy-y);med=np.median(F,0)
    bg=(r>4)&(med<np.percentile(med[r>4],35));b=np.median(F[:,bg],1);ap=r<rap;f=(F-b[:,None,None])[:,ap].sum(1)
    G=F-b[:,None,None];s=G[:,ap].sum(1);cx=(G[:,ap]*xx[ap]).sum(1)/s;cy=(G[:,ap]*yy[ap]).sum(1)/s
    return t,f/np.median(f),b,cx-np.median(cx),cy-np.median(cy),np.median(f)
def prep(z,ra,de,rap=2.6,db=1/5.):
    t,f,b,cx,cy,_=lc(z,ra,de,rap);bb=b-np.median(b);k=(b<np.median(b)+6*1.4826*np.median(np.abs(bb))+40)&(np.abs(f-np.median(f))<.05);t,f,b,cx,cy=[v[k] for v in(t,f,b,cx,cy)]
    q=np.floor(t/db).astype(int);u,j,n=np.unique(q,return_inverse=True,return_counts=True);m=lambda v:np.bincount(j,v)/n;T,Y,B,X_,Y_=[m(v) for v in(t,f,b,cx,cy)];g=n>=.5*np.median(n);T,Y,B,X_,Y_=[v[g] for v in(T,Y,B,X_,Y_)]
    gap=np.diff(T);c=np.r_[0,np.cumsum(gap>.9)];Y=(Y/np.median(Y)-1)*1e3;M=[]
    seg=[] if len(T)==0 else [s for s in np.unique(c) if (c==s).sum()>=12];kk=np.isin(c,seg);T,Y,B,X_,Y_,c=[v[kk] for v in(T,Y,B,X_,Y_,c)]
    for s in seg:
        i=(c==s)*1.;x=(T-T[c==s].mean())/3;M+=[i*20,i*x*8]
    for v in(B,X_,Y_):M.append((v-v.mean())/(v.std()+1e-9)*2)
    return T,Y,np.array(M).T
def sho(tau,S,w0,Q):   # variance S, SHO kernel
    tau=np.abs(tau)
    if Q<=.5+1e-6:return S*np.exp(-w0*tau)*(1+w0*tau)
    e=np.sqrt(4*Q*Q-1);return S*np.exp(-w0*tau/2/Q)*(np.cos(e*w0*tau/2/Q)+np.sin(e*w0*tau/2/Q)/e)
F=2*np.pi*86400e-6   # uHz -> rad/day
def nll(p,D):
    ln,la,lg,lw,lq=p;nu=np.exp(ln)
    if not(1.2<nu<25 and -5<la<5 and -6<lg<5 and -6<lw<2):return 1e9
    o=0.
    for T,Y,M in D:
        t=T[:,None]-T[None];K=sho(t,np.exp(2*la),nu*F,np.exp(lq))+sho(t,np.exp(2*lg),nu*F*.45,1/np.sqrt(2))+M@M.T+np.eye(len(T))*(np.exp(2*lw)+.01**2)
        try:L=cholesky(K,lower=True,check_finite=False,overwrite_a=True)
        except Exception:return 1e9
        a=solve_triangular(L,Y,lower=True,check_finite=False);o+=.5*a@a+np.log(np.diag(L)).sum()
    # weak priors: hump quality ~3 (FWHM ~ nu/3), hump and granulation of similar size
    return o+.5*((lq-np.log(3.))/.25)**2+.5*((la-lg)/.7)**2
def fit(D,nus=np.exp(np.arange(np.log(1.8),np.log(16),.11))):
    p=None;o=[]
    for nu in nus:
        best=None
        for s in ([p] if p is not None else [np.array([.5,.3,-1.5,1.1])]):
            r=minimize(lambda q:nll(np.r_[np.log(nu),q],D),s,method='Nelder-Mead',options=dict(maxiter=70 if p is not None else 200,xatol=.04,fatol=.05));best=r
        p=best.x;o.append(best.fun)
    o=np.array(o);w=np.exp(-(o-o.min()));w/=w.sum();x=np.log(nus);m=(w*x).sum();return np.exp(m),np.sqrt((w*(x-m)**2).sum()),nus[o.argmin()],o-o.min(),nus
def job(a):
    nm,fs,ra,de,ref=a;D=[]
    for f in fs:
        try:
            d=prep(f,ra,de)
            if len(d[0])>30:D.append(d)
        except Exception as e:print(nm,f,repr(e)[:70])
    if not D:return nm,ref,0,np.nan,np.nan,np.nan,[],[]
    n,s,pk,o,nus=fit(D);return nm,ref,len(D),n,s,pk,o,nus
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    c=pd.read_csv('tess/cal/cal.csv');J=[('target',sorted(glob.glob('tess/s00*.zip')),257.573088,32.851431,np.nan)]
    J+=[('target_'+s,[f'tess/s{s}.zip'],257.573088,32.851431,np.nan) for s in('0025','0026','0052','0079')]
    J+=[(str(int(r.KIC)),sorted(glob.glob(f'tess/cal/{int(r.KIC)}_*.zip')),r._9 if hasattr(r,'_9') else r[10],r[11],r.numax) for r in c.itertuples()] if 0 else [(str(int(k)),sorted(glob.glob(f'tess/cal/{int(k)}_*.zip')),ra,de,n) for k,ra,de,n in c[['KIC','_RA','_DE','numax']].values]
    O=[]
    with ProcessPoolExecutor(3) as e:
        for r in e.map(job,J):
            print(f'{r[0]:14s} Kepler {r[1]:.2f}  sectors {r[2]}  TESS {r[3]:.2f} +- {100*r[4]:.0f}%  peak {r[5]:.2f}  ratio {r[3]/r[1]:.2f}',flush=True);O.append(r[:6])
            if r[0]=='target':np.savez('tess/target_prof.npz',o=r[6],nu=r[7])
    pd.DataFrame(O,columns='star nu_kepler n_sectors nu_tess ln_err peak'.split()).to_csv('numax.csv',index=False)
