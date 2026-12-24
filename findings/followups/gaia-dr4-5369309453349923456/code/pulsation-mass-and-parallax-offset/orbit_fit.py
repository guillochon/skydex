"""Joint Gaia along-scan positions and velocities, linear terms marginalised, ensemble sampler (DE + stretch) in numba.
theta = lnP(yr), e, u=(tp-2017.5)/P, w(giant), cos i, Omega, parallax, orbital parallax a0/a1, lnM2 (for M1=1.3), ln jitAL, ln jitRV.  Dark companion, photocentre = giant (flux ratio 0)."""
import numpy as np,numba as nb,sys
import pandas as pd,os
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
    lP,e,u,w,ci,O,pl,po,lM2,lja,ljr=q;M1=pr[0]
    if not(0.<lP<pr[4] and 0<=e<.95 and abs(u)<=.5 and abs(ci)<1 and .2<pl<2 and .2<po<.7 and -3<lM2<4 and -7<lja<0 and -7<ljr<2 and abs(w)<7 and abs(O)<7):return -np.inf
    P=np.exp(lP);M2=np.exp(lM2);M=M1+M2;a1=(M*P*P)**(1/3)*M2/M;si=np.sqrt(1-ci*ci);b1=np.sqrt(1-e*e)
    K=2*np.pi*KAU*a1*si/(P*b1)/ (2*np.pi) *(2*np.pi)/(2*np.pi)*1.
    K=KAU*2*np.pi*a1*si/(P*b1)
    cw,sw,cO,sO=np.cos(w),np.sin(w),np.cos(O),np.sin(O);a=a1*po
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
    return -.5*(c2-q2)-.5*ld-lh +pr[2]*lM2+pr[3]*lP-np.exp(lja)/.05+lja-np.exp(ljr)/.3+ljr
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
    th=np.c_[r.uniform(1.,4.5,m),r.uniform(0,.9,m),r.uniform(-.5,.5,m),r.uniform(-np.pi,np.pi,m),r.uniform(-1,1,m),r.uniform(-np.pi,np.pi,m),r.uniform(.25,.5,m),r.uniform(.3,.5,m),r.uniform(-1,2.5,m),r.uniform(-5,-1,m),r.uniform(-4,0,m)]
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
if __name__=='__main__':
    H=os.path.dirname(os.path.abspath(__file__))+os.sep;A=pd.read_csv(H+'al_transits.csv');R=pd.read_csv(H+'rv_epochs.csv')
    s,l,ac=run(pack(A,R,None,(1.3,.02)),seed=int(sys.argv[1]) if len(sys.argv)>1 else 1,burn=4000,n=4000);s=s[len(s)//4:].reshape(-1,11);M=np.exp(s[:,8]);f=M**3/(M+1.3)**2
    for n,v in(('P yr',np.exp(s[:,0])),('e',s[:,1]),('i deg',np.degrees(np.arccos(s[:,4]))),('mass function Msun',f),('parallax mas',s[:,6]),('orbital parallax mas',s[:,7]),('orbital minus Gaia parallax',s[:,7]-s[:,6])):print(n,np.percentile(v,[2.5,16,50,84,97.5]).round(3))
    pd.DataFrame(np.c_[f,s[:,6],s[:,7]],columns=['f_dyn','parallax','orbital_parallax']).sample(4000,random_state=1).round(5).to_csv(H+'orbit_samples.csv',index=False)
