"""nu_max of a red giant from TESS cutouts. Per sector: Gaussian process = granulation + oscillation hump (sizes tied to nu_max by the Kepler scaling, common factor A)
+ slow red noise + white noise (both free in every sector); background, pointing and a per-orbit cubic are marginalised.
Cutouts (11x11 pixels, MAST TESScut) go in tess/target_<sector>.zip and tess/cal/<KIC>_<sector>.zip. The star lists are calibrators.csv (copy to tess/cal/cal.csv) and dil.csv. Run: pulsation_frequency.py target|cal|dw 1.5"""
import os;os.environ['OPENBLAS_NUM_THREADS']='1'
import zipfile,io,sys,glob,warnings,numpy as np,pandas as pd
from astropy.io import fits;from astropy.wcs import WCS
from scipy.optimize import minimize;from scipy.linalg import cholesky,solve_triangular
warnings.filterwarnings('ignore')
def lc(z,ra,de,rap):
    Z=zipfile.ZipFile(z);h=fits.open(io.BytesIO(Z.read([n for n in Z.namelist() if n.endswith('fits')][0])));d=h[1].data;t=d['TIME'];F=d['FLUX'].astype(float);q=d['QUALITY'];w=WCS(h[2].header);x,y=w.all_world2pix([[ra,de]],0)[0]
    k=((q&~4096)==0)&np.isfinite(t)&np.isfinite(F).all((1,2));t,F=t[k],F[k];yy,xx=np.mgrid[:F.shape[1],:F.shape[2]];r=np.hypot(xx-x,yy-y);med=np.median(F,0)
    bg=(r>4)&(med<np.percentile(med[r>4],35));b=np.median(F[:,bg],1);ap=r<rap;f=(F-b[:,None,None])[:,ap].sum(1)
    G=F-b[:,None,None];s=G[:,ap].sum(1);cx=(G[:,ap]*xx[ap]).sum(1)/s;cy=(G[:,ap]*yy[ap]).sum(1)/s
    return t,f/np.median(f),b,cx-np.median(cx),cy-np.median(cy),np.median(f)
RAP=2.1;DB=1/12.;F=2*np.pi*86400e-6
def prep(z,ra,de,rap=RAP,db=DB):
    t,f,b,cx,cy,_=lc(z,ra,de,rap);bb=b-np.median(b);k=(b<np.median(b)+6*1.4826*np.median(np.abs(bb))+15)&(np.abs(f-np.median(f))<.05);t,f,b,cx,cy=[v[k] for v in(t,f,b,cx,cy)]
    q=np.floor(t/db).astype(int);u,j,n=np.unique(q,return_inverse=True,return_counts=True);m=lambda v:np.bincount(j,v)/n;T,Y,B,X_,Y_=[m(v) for v in(t,f,b,cx,cy)];g=n>=.5*np.median(n);T,Y,B,X_,Y_=[v[g] for v in(T,Y,B,X_,Y_)]
    c=np.r_[0,np.cumsum(np.diff(T)>.9)];Y=(Y/np.median(Y)-1)*1e3;seg=[s for s in np.unique(c) if (c==s).sum()>=36];kk=np.isin(c,seg);T,Y,B,X_,Y_,c=[v[kk] for v in(T,Y,B,X_,Y_,c)]
    # clip single bins that jump from a running median
    r=Y-pd.Series(Y).rolling(9,center=True,min_periods=3).median().values;kk=np.abs(r)<5*1.4826*np.median(np.abs(r));T,Y,B,X_,Y_,c=[v[kk] for v in(T,Y,B,X_,Y_,c)];M=[]
    for s in seg:
        i=(c==s)*1.;x=(T-T[c==s].mean())/6
        for p in range(4):M.append(i*np.where(i>0,x,0)**p*20 if p else i*20)
        for v in(B,X_,Y_):v2=np.where(i>0,(v-v[c==s].mean())/(v[c==s].std()+1e-9),0);M.append(v2*2)
    return T,Y,np.array(M).T
def sho(tau,S,w0,Q):
    if Q<=.5+1e-6:return S*np.exp(-w0*tau)*(1+w0*tau)
    e=np.sqrt(4*Q*Q-1);return S*np.exp(-w0*tau/2/Q)*(np.cos(e*w0*tau/2/Q)+np.sin(e*w0*tau/2/Q)/e)
NUS=np.exp(np.arange(np.log(7),np.log(75),.125))
RA,DE=177.652450,-50.616032;TS=[10,37,64,90,99,100,101,111]
AS=np.log([.5,.7,1.,1.4,2.,2.8])
def sector(d):
    T,Y,M=d;t=np.abs(T[:,None]-T[None]);MM=M@M.T;I=np.diag_indices(len(Y));R0=sho(t,1.,2.5*F,1/np.sqrt(2));out=np.empty((len(NUS),len(AS)))
    def go(B,q):
        lr,lw=q
        if not(-6<lr<4 and -5<lw<3):return 1e9
        K=B+np.exp(2*lr)*R0;K[I]+=np.exp(2*lw)+1e-4
        try:L=cholesky(K,lower=True,check_finite=False,overwrite_a=True)
        except Exception:return 1e9
        a=solve_triangular(L,Y,lower=True,check_finite=False);return .5*a@a+np.log(np.diag(L)).sum()+.5*((lr+1.5)/2)**2
    q=np.array([-1.,-.5])
    for i,nu in enumerate(NUS):
        g=.50*(nu/20)**-.61;h=.33*(nu/20)**-.61;B0=sho(t,g*g,nu*F*.45,1/np.sqrt(2))+sho(t,h*h,nu*F,3.2)
        for j,a in enumerate(AS):
            r=minimize(lambda x:go(np.exp(2*a)*B0+MM,x),q,method='Nelder-Mead',options=dict(maxiter=60 if i+j==0 else 22,initial_simplex=q+np.array([[0,0],[.5,0],[0,.2]]),xatol=.05,fatol=.05));q=r.x;out[i,j]=r.fun
    return out,q
def post(S,A=True):
    o=np.sum(S,0);o=o+.5*((AS-np.log(1.))/.3)[None]**2;w=np.exp(-(o-o.min()));p=w.sum(1);p/=p.sum();x=np.log(NUS);m=(p*x).sum();s=np.sqrt((p*(x-m)**2).sum());pr=-np.log(p+1e-300);return np.exp(m),s,NUS[p.argmax()],pr-pr.min(),np.exp(AS[(w.sum(0)).argmax()])
OWN=pd.read_csv('dil.csv',dtype={'star':str}).set_index('star')
def job1(a):
    nm,f,ra,de,rap=a
    try:
        d=prep(f,ra,de,rap);d=(d[0],d[1]/OWN.loc[nm]['own%d'%round(rap*10)],d[2])   # undo dilution by neighbours
        if len(d[0])<120:return nm,f,None,None
        s,q=sector(d);return nm,f,s,np.r_[np.exp(q),len(d[0])]
    except Exception as e:return nm,f,None,repr(e)[:60]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    m=sys.argv[1];rap=float(sys.argv[2]) if len(sys.argv)>2 else RAP
    f=lambda S:[f'tess/target_{s}.zip' for s in S]
    if m=='target':L=[('target',f(TS),RA,DE,np.nan)]
    elif m=='cal':L=[(str(int(k)),sorted(glob.glob(f'tess/cal/{int(k)}_*.zip')),ra,de,n) for k,ra,de,n in pd.read_csv('tess/cal/cal.csv')[['KIC','_RA','_DE','numax']].values]
    else:L=[('dw%d'%i,sorted(glob.glob(f'tess/dw{i}_*.zip')),r.ra,r.dec,np.nan) for i,r in enumerate(pd.read_csv('tess/dw.csv').itertuples())]
    J=[(l[0],z,l[2],l[3],rap) for l in L for z in l[1]];res={}
    with ProcessPoolExecutor(int(sys.argv[3]) if len(sys.argv)>3 else 3) as e:
        for nm,z,s,q in e.map(job1,J):
            if s is None:print(nm,z,'skipped',q);continue
            res.setdefault(nm,[]).append(s)
            if m=='target':r=post([s]);print(f'  {z} nu {r[0]:.1f} +-{100*r[1]:.0f}% peak {r[2]:.1f} red {q[0]:.2f} white {q[1]:.2f} n {q[2]:.0f} dlnL {r[3][[0,4,8,12,-1]].round(1)}',flush=True)
    O=[]
    for l in L:
        if l[0] not in res:continue
        r=post(res[l[0]]);O.append((l[0],l[4],len(res[l[0]]))+r[:3]+(r[4],));print(f'{l[0]:10s} Kepler {l[4]:.1f} sectors {len(res[l[0]])} TESS {r[0]:.1f} +-{100*r[1]:.0f}% peak {r[2]:.1f} A {r[4]:.2f} ratio {r[0]/l[4]:.2f} ends {r[3][0]:.1f} {r[3][-1]:.1f}',flush=True)
    pd.DataFrame(O,columns='star nu_kepler n_sectors nu_tess ln_err peak amp'.split()).to_csv(f'pulsation_{m}.csv',index=False);np.savez(f'pulsation_{m}.npz',nus=NUS,**{k:np.array(v) for k,v in res.items()})
