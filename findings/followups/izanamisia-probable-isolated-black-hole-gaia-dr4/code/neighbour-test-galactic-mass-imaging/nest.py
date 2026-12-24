"""Nested sampling: flat priors in t0,u0,ln tE,ln piE,phi,ln M (in windows), blend; linear astrometry marginalised (wide Gaussian prior)."""
import json,os; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["OMP_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from model import *
import dynesty,pickle
from concurrent.futures import ProcessPoolExecutor
z={k:np.array(v) for k,v in json.load(open('scale.json')).items()}; F=Fit(ef=ef*z['kp'],ew=ew*z['ka'],mp=z['mp'],ma=z['ma'])
W=1/F.ew; MW=M5*W[:,None]; S0=np.diag([1/25.,1/25.,1/4.,1/400.,1/400.]); CI=MW.T@MW+S0; CC=np.linalg.inv(CI); LD=.5*np.linalg.slogdet(CC)[1]
w2=1/F.ef**2
@njit(cache=True)
def core(v,sgn,nb,res,tp,Pn,Pe,f,w2,ta,An,Ae,w,W,sp,cp,MW,CC,LD):
    p=np.exp(v[3]); pN=p*np.cos(v[4]); pE=p*np.sin(v[4]); tE=np.exp(v[2]); th=KAPPA*np.exp(v[5])*p; g=v[6]
    uN,uE=traj(tp,Pn,Pe,v[0],sgn*v[1],tE,pN,pE); a,_=amag(uN,uE); m=(1-g)*a+g; F0=np.sum(w2*m*f)/np.sum(w2*m*m); c1=np.sum(w2*(f-F0*m)**2)
    uN,uE=traj(ta,An,Ae,v[0],sgn*v[1],tE,pN,pE); a,u2=amag(uN,uE); y=w-th*(uE*sp+uN*cp)/(u2+2)
    if nb==2:  # agnostic brightness-tracking shift, amplitude exp(v7) mas
        h=1-1/((1-g)*a+g); y=y-h*np.exp(v[7])*(np.sin(v[8])*sp+np.cos(v[8])*cp)
    elif nb==1: y=y-lsf(g/((1-g)*a),np.exp(v[7])*(np.sin(v[8])*sp+np.cos(v[8])*cp),res)
    y=y*W; b=np.zeros(5)
    for k in range(5): b[k]=np.sum(MW[:,k]*y)
    c=np.zeros(5)
    for k in range(5): c[k]=np.sum(CC[k]*b)
    return -.5*(c1+np.sum(y*y)-np.sum(b*c))+LD,c
def like(v,sgn,nb,res=90.,ret=False):
    r,c=core(v,sgn,nb,res,tp,Pn,Pe,F.f,w2,ta,An,Ae,F.w,W,sp,cp,MW,CC,LD)
    return c if ret else (r if np.isfinite(r) else -1e300)
def prior(q,win,nb):
    v=np.empty_like(q); v[0]=-40+80*q[0]; v[1]=.1+1.2*q[1]; v[2]=np.log(50)+q[2]*np.log(6); v[3]=np.log(.01)+q[3]*np.log(100); v[4]=2*np.pi*q[4]
    v[5]=np.log(win[0])+q[5]*np.log(win[1]/win[0]); v[6]=.01*40**q[6] if nb==1 else .001*400**q[6]
    if nb==1: v[7]=np.log(10)+q[7]*np.log(30); v[8]=2*np.pi*q[8]
    if nb==2: v[7]=np.log(7*np.sqrt(q[7])+1e-9); v[8]=2*np.pi*q[8]
    return v
def run(a):
    n,sgn,nb,win,seed=a; nd=9 if nb else 7
    s=dynesty.NestedSampler(like,prior,nd,nlive=400,logl_args=(sgn,nb),ptform_args=(win,nb),periodic=[4,8] if nb else [4],sample='rwalk',bound='multi',walks=25,rstate=np.random.default_rng(seed))
    s.run_nested(dlogz=.1,print_progress=False); r=s.results; X=r.samples_equal(rstate=np.random.default_rng(seed)); L=np.array([like(v,sgn,nb,ret=True) for v in X])
    print(n,win,seed,'lnZ %.2f +- %.2f'%(r.logz[-1],r.logzerr[-1]),'M',np.exp(np.percentile(X[:,5],[16,50,84])).round(2),'ncall',r.ncall.sum(),flush=True)
    o=dict(name=n,sgn=sgn,nb=nb,win=win,seed=seed,lnZ=r.logz[-1],err=r.logzerr[-1],X=X,L=L); os.makedirs('nest',exist_ok=True); pickle.dump((o,CC),open(f'nest/{n}_{win[0]}_{seed}.pkl','wb')); return o
if __name__=='__main__':
    import time; from quiet import quiet; quiet(); t=time.time()
    J=[(n,s,nb,w,sd) for sd in (1,2) for n,s,nb in (('minus',-1,0),('plus',1,0),('plus_nb',1,1)) for w in ((.3,1.1),(1.1,2.3),(2.3,30))]
    J+=[('minus_nb',-1,1,(2.3,30),sd) for sd in (1,2)]
    J+=[('plus_track',1,2,w,sd) for sd in (1,2) for w in ((.3,1.1),(1.1,2.3),(2.3,30))]
    J=[j for j in J if not os.path.exists(f'nest/{j[0]}_{j[3][0]}_{j[4]}.pkl')]
    for j in J[int(sys.argv[1])::3]: run(j)
    print(round(time.time()-t))
