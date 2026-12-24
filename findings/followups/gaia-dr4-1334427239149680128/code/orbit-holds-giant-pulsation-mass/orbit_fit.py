"""Orbit fit written for this follow-up: joint Gaia along-scan positions and velocities, linear terms marginalised, ensemble sampler (DE + stretch) in numba.
theta = lnP(yr), e, u=(tp-2017.5)/P, w(giant), cos i, Omega, plx, M1, lnM2, ln jitAL, ln jitRV.  Dark companion, photocentre = giant (flux ratio 0)."""
import numpy as np,numba as nb,sys
import pandas as pd,pathlib
HERE=pathlib.Path(__file__).resolve().parent
KAU=4.740470463533349
@nb.njit(cache=True)
def kep(m,e):
    m-=2*np.pi*np.floor((m+np.pi)/(2*np.pi));E=m+.85*e*(1 if m>0 else -1)
    for _ in range(40):
        f=E-e*np.sin(E)-m;s=f/(1-e*np.cos(E));E-=s
        if abs(s)<1e-11:break
    return E
@nb.njit(cache=True)
def ll(q,kind,t,s,c,pf,y,sg,pr,L,iw,mode):
    lP,e,u,w,ci,O,pl,M1,lM2,lja,ljr=q
    if not(0.<lP<pr[4] and 0<=e<.95 and abs(u)<=.5 and abs(ci)<1 and .2<pl<2 and .2<M1<8 and -3<lM2<4 and -7<lja<0 and -7<ljr<2 and abs(w)<7 and abs(O)<7):return -np.inf
    P=np.exp(lP);M2=np.exp(lM2);M=M1+M2;a1=(M*P*P)**(1/3)*M2/M;si=np.sqrt(1-ci*ci);b1=np.sqrt(1-e*e)
    K=KAU*2*np.pi*a1*si/(P*b1)
    cw,sw,cO,sO=np.cos(w),np.sin(w),np.cos(O),np.sin(O);a=a1*pl
    A=a*(cw*cO-sw*sO*ci);B=a*(cw*sO+sw*cO*ci);F=a*(-sw*cO-cw*sO*ci);G=a*(-sw*sO+cw*cO*ci)
    k=L.shape[1];H=np.zeros((k,k));b=np.zeros(k);c2=0.;ld=0.;ja=np.exp(2*lja);jr=np.exp(2*ljr)
    for i in range(len(t)):
        E=kep(2*np.pi*((t[i]-2017.5)/P-u),e);cE,sE=np.cos(E),np.sin(E)
        if kind[i]==0:
            X=cE-e;Y=b1*sE;r=y[i]-(A*X+F*Y)*c[i]-(B*X+G*Y)*s[i]-pl*pf[i];v=sg[i]**2+ja
        else:
            d=1-e*cE;cn=(cE-e)/d;sn=b1*sE/d;r=y[i]-K*(cw*cn-sw*sn+e*cw);v=sg[i]**2+(jr if kind[i]==1 else 0.)
        c2+=r*r/v;ld+=np.log(v)
        for z in range(k):
            if L[i,z]!=0:
                b[z]+=r*L[i,z]/v
                for x in range(z+1):H[z,x]+=L[i,z]*L[i,x]/v
    for z in range(k):H[z,z]+=iw[z]
    q2=0.;lh=0.
    for i in range(k):
        for j in range(i+1):
            x=H[i,j]
            for z in range(j):x-=H[i,z]*H[j,z]
            if i==j:H[i,i]=np.sqrt(x)
            else:H[i,j]=x/H[j,j]
        x=b[i]
        for z in range(i):x-=H[i,z]*b[z]
        b[i]=x/H[i,i];q2+=b[i]**2;lh+=np.log(H[i,i])
    if mode==1:return c2-q2
    return -.5*(c2-q2)-.5*ld-lh -.5*((M1-pr[0])/pr[1])**2-4*np.log(pl)+pr[2]*lM2+pr[3]*lP-np.exp(lja)/.05+lja-np.exp(ljr)/.3+ljr
@nb.njit(cache=True)
def many(T,D):
    o=np.empty(len(T))
    for i in range(len(T)):o[i]=ll(T[i],*D,0)
    return o
@nb.njit(cache=True)
def mc(p,l,n,thin,seed,D):
    np.random.seed(seed);N,d=p.shape;out=np.empty((n//thin,N,d));ol=np.empty((n//thin,N));ac=0
    for it in range(n):
        for i in range(N):
            a=np.random.randint(N);b=np.random.randint(N)
            while a==i:a=np.random.randint(N)
            while b==i or b==a:b=np.random.randint(N)
            lf=0.;u=np.random.random()
            if u<.4:
                z=(np.random.random()+1)**2/2;q=p[a]+z*(p[i]-p[a]);lf=(d-1)*np.log(z)
            else:
                g=2.38/np.sqrt(2*d)*(1. if u<.6 else .35 if u<.85 else 1.7) if u<.95 else 1.
                q=p[i]+g*(p[a]-p[b])
                for j in range(d):q[j]+=1e-6*np.random.normal()
            lq=ll(q,*D,0)
            if np.log(np.random.random())<lq-l[i]+lf:p[i]=q;l[i]=lq;ac+=1
        if it%thin==0 and it//thin<n//thin:out[it//thin]=p;ol[it//thin]=l
    return out,ol,ac/n/N
def pack(A,R,lam=None,m1=(1.28,.30),pm2=0.,pP=0.,Pmax=200.):
    na,nr=len(A),len(R);nl=0 if lam is None else len(lam);n=na+nr+nl
    kind=np.r_[np.zeros(na),np.ones(nr),np.full(nl,2)].astype(np.int64);T=np.r_[A.t,R.t,[x[0] for x in lam] if nl else []].astype(float)
    s=np.r_[np.sin(A.psi),np.zeros(nr+nl)];c=np.r_[np.cos(A.psi),np.zeros(nr+nl)];pf=np.r_[A.pf,np.zeros(nr+nl)]
    y=np.r_[A.y,R.v,[x[1] for x in lam] if nl else []].astype(float);sg=np.r_[A.s,R.s,[x[2] for x in lam] if nl else []].astype(float)
    dt=T-2017.5;g=(kind>0)*1.;L=np.c_[s,c,s*dt,c*dt,g]
    return (kind,T,s,c,pf,y,sg,np.array([m1[0],m1[1],pm2,pP,np.log(Pmax)]),L,np.array([1/500.**2,1/500.**2,1/50.**2,1/50.**2,1/200.**2]))
def run(D,seed=1,N=66,burn=7000,n=8000,thin=20,seeds=200000):
    r=np.random.default_rng(seed);m=seeds
    th=np.c_[r.uniform(1.,4.5,m),r.uniform(0,.9,m),r.uniform(-.5,.5,m),r.uniform(-np.pi,np.pi,m),r.uniform(-1,1,m),r.uniform(-np.pi,np.pi,m),r.uniform(.7,.9,m),r.uniform(.8,1.6,m),r.uniform(-1,2.5,m),r.uniform(-5,-1,m),r.uniform(-4,0,m)]
    # coarse-to-fine: tempered start by inflating errors
    p=None
    for f in(30.,8.,2.,1.):
        E=list(D);E[6]=D[6]*f;E=tuple(E)
        if p is None:l=many(th,E);p=th[np.argsort(-l)[:N]].copy()
        l=many(p,E);nn=burn//2 if f==1. else burn//4;_,_,ac=mc(p,l,nn,50,int(r.integers(1e9)),E)
        l=many(p,E);g=np.flatnonzero(l>l.max()-18);p=p[r.choice(g,N)]+1e-5*r.normal(size=p.shape)
        l=many(p,E);b=~np.isfinite(l);p[b]=p[np.argmax(l)]+1e-7*r.normal(size=(b.sum(),p.shape[1]))
    l=many(p,D);_,_,_=mc(p,l,burn//2,50,int(r.integers(1e9)),D);l=many(p,D)
    return mc(p,l,n,thin,int(r.integers(1e9)),D)
def K1(q):
    P,M2,M1=np.exp(q[:,0]),np.exp(q[:,8]),q[:,7];M=M1+M2;return KAU*2*np.pi*(M*P*P)**(1/3)*M2/M*np.sqrt(1-q[:,4]**2)/P/np.sqrt(1-q[:,1]**2)
def summ(nm,s,l,ac,D):
    N=s.shape[1];h=len(s)//2;W=s.var(0,ddof=1).mean(0);B=s.mean(0).var(0,ddof=1);x=s.reshape(-1,s.shape[2]);a=np.sort(s[:h].reshape(-1,s.shape[2])[:,8]);b=np.sort(s[h:].reshape(-1,s.shape[2])[:,8])
    P=np.exp(x[:,0]);M=np.exp(x[:,8]);k=K1(x);f=lambda v:'%.2f [%.2f %.2f %.2f %.2f]'%tuple(np.percentile(v,[50,2.5,16,84,97.5]))
    bst=x[np.argmax(l.reshape(-1))];c2=ll(bst,*D,1)
    print(f'{nm:26s} n={len(D[1])} chi2(best) {c2:.1f} acc {ac:.2f} half-med M2 {np.exp(np.median(a)):.2f}/{np.exp(np.median(b)):.2f}\n   P {f(P)} e {f(x[:,1])} i {f(np.degrees(np.arccos(x[:,4])))} plx {f(x[:,6])}\n   K1 {f(k)} M2 {f(M)} jAL {np.exp(np.median(x[:,9])):.3f} jRV {np.exp(np.median(x[:,10])):.2f} | P(M2>1.92) {np.mean(M>1.92):.3f} >2.2 {np.mean(M>2.2):.3f} >2.5 {np.mean(M>2.5):.3f} >3 {np.mean(M>3):.3f}',flush=True)
    return bst
def data():
    return pd.read_csv(HERE/'al_transits.csv'),pd.read_csv(HERE/'rv_epochs.csv')
if __name__=='__main__':
    A,R=data();LAM=[(2014.22806,-39.4,1.5)];old=A[A.in_finding==1]
    for name,a,lam,m1 in (('93 transits, Gaia only',A,None,(1.15,.20)),('93 transits + LAMOST',A,LAM,(1.15,.20)),('75 transits of the finding',old,None,(1.15,.20)),('giant of 0.98 Suns',A,None,(.98,.06)),('giant of 1.28 Suns',A,None,(1.28,.30))):
        D=pack(a,R,lam,m1);s,l,ac=run(D,seed=1);summ(name,s,l,ac,D)
