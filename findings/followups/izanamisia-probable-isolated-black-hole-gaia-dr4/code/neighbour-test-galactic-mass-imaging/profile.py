import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from model import *
from scipy.optimize import least_squares
import json
from concurrent.futures import ProcessPoolExecutor
z={k:np.array(v) for k,v in json.load(open('scale.json')).items()}; F=Fit(ef=ef*z['kp'],ew=ew*z['ka'],mp=z['mp'],ma=z['ma'])
def parts_M(F,x,M,nb,res=90.,gmin=None):
    t0,u0,l,pN,pE,g=x[:6]; tE=np.exp(l); th=KAPPA*M*np.hypot(pN,pE)
    uN,uE=traj(tp,Pn,Pe,t0,u0,tE,pN,pE); a,_=amag(uN,uE); m=(1-g)*a+g
    W=F.mp/F.ef**2; F0=np.sum(W*m*F.f)/np.sum(W*m*m); rp=(F.f-F0*m)/F.ef*F.mp
    uN,uE=traj(ta,An,Ae,t0,u0,tE,pN,pE); a,u2=amag(uN,uE); k=(uE*sp+uN*cp)/(u2+2); y=F.w-th*k
    if nb=='track':  # agnostic brightness-tracking term, free amplitude, zero at baseline
        h=1-1/((1-g)*a+g); y=y-h*(x[6]*sp+x[7]*cp)
    elif nb: 
        fr=g/((1-g)*a); eta=x[6]*sp+x[7]*cp; y=y-lsf(fr,eta,res)
    W=F.ma/F.ew; c,*_=np.linalg.lstsq(M5*W[:,None],y*W,rcond=None)
    return rp,(y-M5@c)*W
def job(a):
    name,sgn,nb,M,res,d,g=a; r=np.random.default_rng(1); best=None; n=8 if nb else 6; q0=5. if nb=='track' else 60.
    lo=np.array([-60,.05 if sgn>0 else -1.5,np.log(50),-.8,-.8,0,-400,-400][:n],float);hi=np.array([60,1.5 if sgn>0 else -.05,np.log(350),.8,.8,.6,400,400][:n],float)
    for i in range(20 if nb else 8):
        pe0=r.uniform(.08,.2); ang=np.radians(270+r.normal(0,12)); x=np.array([r.normal(5,5),sgn*r.uniform(.4,.75),np.log(r.uniform(90,125)),pe0*np.cos(ang),pe0*np.sin(ang),r.uniform(.005,.25),*(r.normal(0,q0,2))][:n])
        if d is None: fun=lambda x:np.concatenate(parts_M(F,x,M,nb,res)); X=x;L,H=lo,hi;sc=np.array([3,.05,.05,.03,.03,.05,q0/2,q0/2][:n])
        else:  # neighbour at fixed separation and light fraction, free mass and angle
            def fun(v):
                xx=np.array([*v[:5],g,d*np.sin(v[6]),d*np.cos(v[6])]); return np.concatenate(parts_M(F,xx,np.exp(v[5]),nb,res))
            X=np.array([*x[:5],np.log(4),r.uniform(0,6.28)]);L=np.r_[lo[:5],np.log(.3),-10];H=np.r_[hi[:5],np.log(40),16];sc=np.array([3,.05,.05,.03,.03,.3,1])
        try:q=least_squares(fun,np.clip(X,L+1e-6,H-1e-6),bounds=(L,H),x_scale=sc,max_nfev=100)
        except Exception: continue
        if best is None or q.cost<best.cost: best=q
    return dict(name=name,M=M if d is None else float(np.exp(best.x[5])),d=d,g=g,chi=2*best.cost,x=best.x.tolist())
if __name__=='__main__':
    from quiet import quiet; quiet()
    Ms=[1,1.35,1.7,2,2.25,2.5,2.8,3.2,3.6,4,4.5,5,5.5,6.2,7,8.5,10,13]
    J=[(n,s,nb,M,90.,None,None) for n,s,nb in (('u0- pure',-1,None),('u0+ pure',1,None),('u0+ track',1,'track'),('u0+ neighbour',1,'lsf'),('u0- neighbour',-1,'lsf')) for M in Ms]
    J+=[('map',1,'lsf',None,90.,d,g) for d in (15,25,40,60,80,100,130,170,220) for g in (.02,.04,.06,.1,.15,.2,.27,.35)]
    with ProcessPoolExecutor(3) as ex: R=list(ex.map(job,J,chunksize=2))
    json.dump(R,open('profile.json','w')); m0=min(r['chi'] for r in R if r['name']=='u0- pure'); print('min',m0)
    print('M',*Ms)
    for n in dict.fromkeys(r['name'] for r in R if r['name']!='map'): print(n,*[round(r['chi']-m0,1) for r in R if r['name']==n])
    for d in (15,25,40,60,80,100,130,170,220): print(d,*['%5.1f(%.1f)'%(r['chi']-m0,r['M']) for r in R if r['name']=='map' and r['d']==d])
