"""Own orbit code for WDJ1203-0351: Gaia DR4 transits plus ground positions. Linear terms projected out; batched likelihood.
theta = log10 P, sqrt(e)cos w, sqrt(e)sin w, node, cos i, phase, log10 M2, parallax, M1"""
import numpy as np,pandas as pd,os,ast
HERE=os.path.dirname(os.path.abspath(__file__));RA0,DE0=180.86306815451255,-3.864037144277185
def load(path):
    d=pd.read_csv(path);A=lambda s,f=float:np.array([f(x.strip()) for x in s.strip('()').split(',')]);R=[]
    for r in d.itertuples():
        u=A(r.used_by_agis_al,lambda x:x=='true')
        if not u.any():continue
        w,e,t,p=[A(getattr(r,k))[u] for k in('centroid_pos_al','centroid_pos_error_al','obs_time_tcb','scan_pos_angle')];k=np.isfinite(w+e+p);w,e,t,p=w[k],e[k],t[k],np.radians(p[k]);W=1/e**2
        R.append((2010+(t*W).sum()/W.sum()/1e9/86400/365.25,(w*W).sum()/W.sum(),W.sum()**-.5,np.arctan2((np.sin(p)*W).sum(),(np.cos(p)*W).sum()),r.parallax_factor_al))
    return np.array(sorted(R)).T
def sun(t):
    n=(t-2000)*365.25;L=np.radians(280.46+.9856474*n);G=np.radians(357.528+.9856003*n);l=L+np.radians(1.915*np.sin(G)+.02*np.sin(2*G));R=1.00014-.01671*np.cos(G);e=np.radians(23.439);return -R*np.cos(l),-R*np.sin(l)*np.cos(e),-R*np.sin(l)*np.sin(e)
def pfac(t):
    x,y,z=sun(t);a,d=np.radians(RA0),np.radians(DE0);return x*np.sin(a)-y*np.cos(a),x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-z*np.cos(d)
def orb(t,th):
    """photocentre offset (east,north) mas for a batch of theta (n,9) at times t"""
    th=np.atleast_2d(th);P=10**th[:,0:1];e=np.minimum(th[:,1:2]**2+th[:,2:3]**2,.98);w=np.arctan2(th[:,2:3],th[:,1:2]);O=th[:,3:4];ci=th[:,4:5];m2=10**th[:,6:7];m1=th[:,8:9]
    a=th[:,7:8]*(P*P*(m1+m2))**(1/3)*m2/(m1+m2);M=np.mod(2*np.pi*((t[None]-2017.5)/P-th[:,5:6])+np.pi,2*np.pi)-np.pi
    E=M+.85*np.sign(np.sin(M))*e
    for _ in range(9):
        s,c=np.sin(E),np.cos(E);f=E-e*s-M;fp=1-e*c;E=E-f/(fp-.5*f*e*s/fp)
    X=np.cos(E)-e;Y=np.sqrt(1-e*e)*np.sin(E);cw,sw,cO,sO=np.cos(w),np.sin(w),np.cos(O),np.sin(O)
    return a*((cw*sO+sw*cO*ci)*X+(-sw*sO+cw*cO*ci)*Y),a*((cw*cO-sw*sO*ci)*X+(-sw*cO-cw*sO*ci)*Y)
class Fit:
    def __init__(s,path,jit=.0,scale=1.,ground=(),free=()):
        """ground: dict name->(t,x,y,ex,ey); names in `free` get their own constant offset"""
        s.t,s.w,e,s.psi,s.pf=load(path);s.e=np.hypot(e,jit)*scale;s.g=dict(ground);s.free=[k for k in s.g if k in free];nf=len(s.free)
        def row(t,sn,cs,z=None):
            B=np.zeros((len(t),4+2*nf));d=t-2017.5;B[:,0]=sn;B[:,1]=cs;B[:,2]=sn*d;B[:,3]=cs*d
            if z is not None:B[:,4+2*z]=sn;B[:,5+2*z]=cs
            return B
        A=[row(s.t,np.sin(s.psi),np.cos(s.psi))/s.e[:,None]]
        for k,(t,x,y,ex,ey) in s.g.items():
            z=s.free.index(k) if k in s.free else None;A+=[row(t,1+0*t,0*t,z)/ex[:,None],row(t,0*t,1+0*t,z)/ey[:,None]]
        s.A=np.vstack(A);s.Q=np.linalg.qr(s.A)[0];s.pin=np.linalg.pinv(s.A);s.cov=np.linalg.inv(s.A.T@s.A);s.n=len(s.A);s.ng=len(s.t)
    def raw(s,th):
        th=np.atleast_2d(th);pl=th[:,7:8];x,y=orb(s.t,th);R=[(s.w-pl*s.pf-x*np.sin(s.psi)-y*np.cos(s.psi))/s.e]
        for k,(t,X,Y,ex,ey) in s.g.items():
            fa,fd=pfac(t);x,y=orb(t,th);R+=[(X-pl*fa-x)/ex,(Y-pl*fd-y)/ey]
        return np.hstack(R)
    def res(s,th):r=s.raw(th);return r-(r@s.Q)@s.Q.T
    def chi2(s,th):r=s.res(th);return (r*r).sum(1)
    def lin(s,th):return s.raw(th)@s.pin.T
    def predict(s,th,t,rng=None):
        th=np.atleast_2d(th);l=s.lin(th)
        if rng is not None:l=l+rng.multivariate_normal(np.zeros(l.shape[1]),s.cov,len(l))
        fa,fd=pfac(t);x,y=orb(t,th);d=(t-2017.5)[None];pl=th[:,7:8];return l[:,0:1]+l[:,2:3]*d+pl*fa+x,l[:,1:2]+l[:,3:4]*d+pl*fd+y
M1,EM1=.84,.05
def lnprior(th):
    e=th[:,1]**2+th[:,2]**2;b=(th[:,0]>np.log10(.5))&(th[:,0]<2.5)&(e<.95)&(abs(th[:,4])<1)&(th[:,6]>-1.5)&(th[:,6]<1.7)&(th[:,7]>3)&(th[:,7]<25)&(th[:,8]>.4)&(th[:,8]<1.3)&(abs(th[:,5])<=.5)&(abs(th[:,3])<=np.pi)
    return np.where(b,-.5*((th[:,8]-M1)/EM1)**2,-np.inf)
def wrap(th):th=th.copy();th[:,5]=np.mod(th[:,5]+.5,1)-.5;th[:,3]=np.mod(th[:,3]+np.pi,2*np.pi)-np.pi;return th
def lnpost(th,F):
    lp=lnprior(th);k=np.isfinite(lp);o=np.full(len(th),-np.inf)
    if k.any():o[k]=lp[k]-.5*F.chi2(th[k])
    return o
def seeds(F,n=400000,top=40,seed=1,m2=None,rng=None):
    """random search then least squares"""
    from scipy.optimize import least_squares
    r=np.random.default_rng(seed);U=r.uniform(size=(n,7));e=U[:,1]**1*.93;w=U[:,2]*2*np.pi;T=np.column_stack([np.log10(3)+U[:,0]*(2.2-np.log10(3)),np.sqrt(e)*np.cos(w),np.sqrt(e)*np.sin(w),(U[:,3]-.5)*2*np.pi,2*U[:,4]-1,U[:,5]-.5,-.4+1.6*U[:,6] if m2 is None else np.full(n,np.log10(m2)),np.full(n,11.),np.full(n,M1)])
    c=np.concatenate([F.chi2(q) for q in np.array_split(T,max(1,n//20000))]);T=T[np.argsort(c)[:top]];out=[]
    fix=[] if m2 is None else [6]
    ix=[i for i in range(9) if i not in fix]
    lo=np.array([-.3,-.97,-.97,-20,-1,-5,-1.5,3,.4]);hi=np.array([2.5,.97,.97,20,1,5,1.7,25,1.3])
    def f(q,b):
        th=b.copy();th[ix]=q;return np.r_[F.res(th)[0],(th[8]-M1)/EM1,50*max(0,th[1]**2+th[2]**2-.95)]
    for b in T:
        try:s=least_squares(f,b[ix],args=(b,),bounds=(lo[ix],hi[ix]),x_scale='jac',max_nfev=150)
        except Exception:continue
        th=b.copy();th[ix]=s.x;out.append((2*s.cost,th))
    out.sort(key=lambda z:z[0]);return out
def mcmc(F,start,nw=256,n=6000,seed=2):
    import emcee
    r=np.random.default_rng(seed);np.random.seed(seed);c0=start[0][0];S=[t for c,t in start if c<c0+25];p=[]
    while len(p)<nw:
        t=S[r.integers(len(S))]+r.normal(size=9)*[.01,.01,.01,.02,.01,.005,.01,.1,.03]
        t=wrap(t[None]);t[0,4]=np.clip(t[0,4],-.99,.99)
        if np.isfinite(lnprior(t)[0]):p.append(t[0])
    s=emcee.EnsembleSampler(nw,9,lambda x:lnpost(x,F),vectorize=True,moves=[(emcee.moves.DEMove(),.7),(emcee.moves.DESnookerMove(),.1),(emcee.moves.StretchMove(),.2)])
    s.run_mcmc(np.array(p),n);c=s.get_chain(discard=n//3,thin=10);tau=s.get_autocorr_time(quiet=True,discard=n//3)
    h=c.shape[0]//2;return c.reshape(-1,9),dict(tau=float(np.max(tau)),acc=float(s.acceptance_fraction.mean()),half=[[float(np.median(10**c[:h,:,j])),float(np.median(10**c[h:,:,j]))] for j in(0,6)])
