"""Orbit from the raw Gaia DR4 along-scan positions alone. Five linear astrometric terms are marginalised (parallax sampled); ensemble sampler.
theta = ln P[yr], e, u=(tp-2017.5)/P, w(star), cos i, Omega, parallax, M1, ln M2, ln jitter.  Dark companion.
Usage: python orbit_fit.py [all|all_seed2|zp+0.025|zp+0.056|zp+0.056_m1.05|fov1|fov2|half1|half2|even|odd]  (under a minute each)"""
import numpy as np,numba as nb,pandas as pd,pathlib,sys,json
KAU=4.740470463533349
@nb.njit(cache=True)
def kep(m,e):
    m-=2*np.pi*np.floor((m+np.pi)/(2*np.pi));E=m+.85*e*(1 if m>0 else -1)
    for _ in range(40):
        f=E-e*np.sin(E)-m;s=f/(1-e*np.cos(E));E-=s
        if abs(s)<1e-11:break
    return E
@nb.njit(cache=True)
def ll(q,t,s,c,pf,y,sg,pr,mode):
    lP,e,u,w,ci,O,pl,M1,lM2,lj=q
    if not(-1.2<lP<.6 and 0<=e<.95 and abs(u)<=.5 and abs(ci)<1 and .3<pl<1.4 and .5<M1<2 and -3<lM2<3 and -8<lj<0 and abs(w)<9 and abs(O)<9):return -np.inf
    P=np.exp(lP);M2=np.exp(lM2);M=M1+M2;a=(M*P*P)**(1/3)*M2/M*pl;b1=np.sqrt(1-e*e)
    cw,sw,cO,sO=np.cos(w),np.sin(w),np.cos(O),np.sin(O)
    A=a*(cw*cO-sw*sO*ci);B=a*(cw*sO+sw*cO*ci);F=a*(-sw*cO-cw*sO*ci);G=a*(-sw*sO+cw*cO*ci)
    H=np.zeros((4,4));b=np.zeros(4);c2=0.;ld=0.;ja=np.exp(2*lj);L=np.zeros(4)
    for i in range(len(t)):
        E=kep(2*np.pi*(t[i]/P-u),e);X=np.cos(E)-e;Y=b1*np.sin(E)
        r=y[i]-(A*X+F*Y)*c[i]-(B*X+G*Y)*s[i]-pl*pf[i];v=sg[i]**2+ja
        c2+=r*r/v;ld+=np.log(v);L[0]=s[i];L[1]=c[i];L[2]=s[i]*t[i];L[3]=c[i]*t[i]
        for z in range(4):
            b[z]+=r*L[z]/v
            for x in range(z+1):H[z,x]+=L[z]*L[x]/v
    q2=0.;lh=0.
    for i in range(4):
        H[i,i]+=1e-6
        for j in range(i+1):
            x=H[i,j]
            for z in range(j):x-=H[i,z]*H[j,z]
            if i==j:H[i,i]=np.sqrt(x)
            else:H[i,j]=x/H[j,j]
        x=b[i]
        for z in range(i):x-=H[i,z]*b[z]
        b[i]=x/H[i,i];q2+=b[i]**2;lh+=np.log(H[i,i])
    if mode==1:return c2-q2
    return -.5*(c2-q2)-.5*ld-lh-.5*((M1-pr[0])/pr[1])**2-.5*((pl-pr[2])/pr[3])**2-4*np.log(pl)-np.exp(lj)/.05+lj
@nb.njit(cache=True)
def many(T,D):
    o=np.empty(len(T))
    for i in range(len(T)):o[i]=ll(T[i],*D,0)
    return o
@nb.njit(cache=True)
def mc(p,l,n,thin,seed,D):
    np.random.seed(seed);N,d=p.shape;out=np.empty((n//thin,N,d));ac=0
    for it in range(n):
        for i in range(N):
            a=np.random.randint(N);b=np.random.randint(N)
            while a==i:a=np.random.randint(N)
            while b==i or b==a:b=np.random.randint(N)
            lf=0.;u=np.random.random()
            if u<.4:
                z=(np.random.random()+1)**2/2;q=p[a]+z*(p[i]-p[a]);lf=(d-1)*np.log(z)
            else:
                g=2.38/np.sqrt(2*d)*(1. if u<.6 else .35 if u<.9 else 1.7);q=p[i]+g*(p[a]-p[b])
                for j in range(d):q[j]+=1e-6*np.random.normal()
            lq=ll(q,*D,0)
            if np.log(np.random.random())<lq-l[i]+lf:p[i]=q;l[i]=lq;ac+=1
        if it%thin==0 and it//thin<n//thin:out[it//thin]=p
    return out,ac/n/N
def pack(A,m1=(1.12,.08),zp=0.,plp=(.7,9.)):
    # zp: true parallax = fitted parallax + zp. Handled by moving zp*pf into the data.
    return (A.t.values-2017.5,np.sin(A.psi.values),np.cos(A.psi.values),A.pf.values,A.y.values+zp*A.pf.values,A.s.values,np.array([*m1,*plp]))
def run(D,seed=1,N=60,burn=4000,n=5000,thin=10,seeds=60000):
    r=np.random.default_rng(seed);m=seeds
    th=np.c_[r.uniform(-1.15,.55,m),r.uniform(0,.9,m),r.uniform(-.5,.5,m),r.uniform(-np.pi,np.pi,m),r.uniform(-1,1,m),r.uniform(0,np.pi,m),r.uniform(.6,.85,m),r.normal(1.12,.05,m),r.uniform(-1,2,m),r.uniform(-5,-2,m)]
    p=None
    for f in(10.,5.,2.5,1.5,1.):
        E=list(D);E[5]=D[5]*f;E=tuple(E)
        if p is None:l=many(th,E);p=th[np.argsort(-l)[:N]].copy()
        l=many(p,E);mc(p,l,burn//4,50,int(r.integers(1e9)),E)
        l=many(p,E);g=np.flatnonzero(l>l.max()-20);p=p[r.choice(g,N)]+1e-4*r.normal(size=p.shape)
    l=many(p,D);mc(p,l,burn,50,int(r.integers(1e9)),D);l=many(p,D)
    o,ac=mc(p,l,n,thin,int(r.integers(1e9)),D)
    x=o.reshape(-1,10);k=np.mod(x[:,5],2*np.pi)>np.pi;x[:,3]-=np.pi*k;x[:,5]=np.mod(x[:,5],np.pi);x[:,3]=np.mod(x[:,3],2*np.pi)
    return o,ac
def K1(q):
    P,M2,M1=np.exp(q[:,0]),np.exp(q[:,8]),q[:,7];M=M1+M2;return KAU*2*np.pi*(M*P*P)**(1/3)*M2/M*np.sqrt(1-q[:,4]**2)/P/np.sqrt(1-q[:,1]**2)
def rvcurve(q,t):
    """star's velocity (km/s, minus systemic) at t [yr since 2017.5]; overall sign unknown from astrometry"""
    P=np.exp(q[0]);E=np.array([kep(2*np.pi*(x/P-q[2]),q[1]) for x in t]);d=1-q[1]*np.cos(E);cn=(np.cos(E)-q[1])/d;sn=np.sqrt(1-q[1]**2)*np.sin(E)/d
    return K1(q[None])[0]*(np.cos(q[3])*cn-np.sin(q[3])*sn+q[1]*np.cos(q[3]))
def data(f='al_transits.csv'):
    A=pd.read_csv(pathlib.Path(__file__).with_name(f));A.columns=['id','t','y','s','psi','pf','zeta'];return A
def summ(nm,o,ac,D):
    x=o.reshape(-1,10);h=len(o)//2;f=lambda v:[round(float(a),3) for a in np.percentile(v,[50,16,84,2.5,97.5])];M=np.exp(x[:,8])
    L=many(x[::7],D);b=x[::7][np.argmax(L)]
    r=dict(name=nm,n=len(D[0]),chi2=round(ll(b,*D,1),1),acc=round(ac,2),halfM2=[round(float(np.exp(np.median(o[:h,:,8]))),3),round(float(np.exp(np.median(o[h:,:,8]))),3)],P=f(np.exp(x[:,0])*365.25),e=f(x[:,1]),inc=f(np.degrees(np.arccos(x[:,4]))),plx=f(x[:,6]),M2=f(M),K1=f(K1(x)),jit=f(np.exp(x[:,9])),p138=round(float((M>1.38).mean()),4),p122=round(float((M>1.22).mean()),4))
    print(json.dumps(r),flush=True);return r
if __name__=='__main__':
    A=data();h=np.arange(len(A));tm=A.t.median()
    sel={'all':(h>=0,{}),'all_seed2':(h>=0,{}),'zp+0.025':(h>=0,dict(zp=.025)),'zp+0.056':(h>=0,dict(zp=.056)),'zp+0.056_m1.05':(h>=0,dict(zp=.056,m1=(1.05,.08))),'fov1':(A.zeta.values>0,{}),'fov2':(A.zeta.values<=0,{}),'half1':((A.t<tm).values,{}),'half2':((A.t>=tm).values,{}),'even':(h%2==0,{}),'odd':(h%2==1,{})}
    nm=sys.argv[1] if len(sys.argv)>1 else 'all';m,k=sel[nm];D=pack(A[m],**k);o,ac=run(D,seed=2 if nm=='all_seed2' else 1);r=summ(nm,o,ac,D)
