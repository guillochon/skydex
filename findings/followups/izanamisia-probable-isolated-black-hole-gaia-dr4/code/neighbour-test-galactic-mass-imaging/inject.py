"""Injected events at the real epochs: (a) dark lenses of several masses, u0<0, scored by both u0 signs; (b) u0>0 lens + real neighbour.
Records recovered mass, Delta chi2 between signs, and cost of M=2.5."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import profile as PR
from model import *
from scipy.optimize import least_squares
import json
from concurrent.futures import ProcessPoolExecutor
z={k:np.array(v) for k,v in json.load(open('scale.json')).items()}
def fit(F,sgn,M=None,x0=None,seed=0):
    r=np.random.default_rng(seed); B=None
    for i in range(5):
        a=np.radians(270+r.normal(0,10)); p=r.uniform(.07,.25); x=np.array([r.normal(5,5),sgn*r.uniform(.45,.75),np.log(r.uniform(90,120)),p*np.cos(a),p*np.sin(a),r.uniform(.002,.1)])
        if x0 is not None and i==0: x=x0.copy()
        lo=np.array([-60,.05 if sgn>0 else -1.5,np.log(50),-.9,-.9,0]);hi=np.array([60,1.5 if sgn>0 else -.05,np.log(350),.9,.9,.4])
        fun=(lambda x:np.concatenate(F.parts(x)[:2])) if M is None else (lambda x:np.concatenate(PR.parts_M(F,x,M,None)))
        q=least_squares(fun,np.clip(x,lo+1e-6,hi-1e-6),bounds=(lo,hi),x_scale=[3,.05,.05,.03,.03,.05],max_nfev=60)
        if B is None or q.cost<B.cost:B=q
    x=B.x; m=F.parts(x)[2][5]/KAPPA/np.hypot(x[3],x[4]) if M is None else M
    return 2*B.cost,m
def one(a):
    M,sgn,nb,seed=a; r=np.random.default_rng(seed+1000*int(M*10)+(7 if nb else 0)); th=r.normal(4.8,.3); p=th/KAPPA/M; an=np.radians(270)
    x=(r.normal(5,4),sgn*r.uniform(.5,.75),r.uniform(95,120),p*np.cos(an),p*np.sin(an)); g=.19 if nb else 0.
    A_,_=amag(*traj(tp,Pn,Pe,*x)); f=((1-g)*A_+g)+0; ep=PR.F.ef; f=f+r.normal(0,1,len(f))*ep
    uN,uE=traj(ta,An,Ae,*x); A2,u2=amag(uN,uE); y=M5@np.array([0,0,.3,-2.5,-7.7])+th*(uE*sp+uN*cp)/(u2+2)
    if nb: y=y+lsf(g/((1-g)*A2),27*(np.sin(np.radians(170))*sp+np.cos(np.radians(170))*cp),90.)
    F=Fit(f=f,w=y+r.normal(0,1,len(y))*PR.F.ew,ef=ep,ew=PR.F.ew)
    cm,mm=fit(F,-1,seed=seed); cp_,mp_=fit(F,1,seed=seed); c25,_=fit(F,-1,M=2.5,seed=seed); c25p,_=fit(F,1,M=2.5,seed=seed)
    return dict(M=M,sgn=sgn,nb=nb,cm=cm,mm=mm,cp=cp_,mp=mp_,c25=min(c25,c25p))
if __name__=='__main__':
    from quiet import quiet; quiet()
    J=[(M,-1,False,s) for s in range(20) for M in (1.4,2.1,3.5,5.3)]+[(3.5,1,False,s) for s in range(12)]+[(M,1,True,s) for s in range(20) for M in (1.4,2.1,4.1)]
    if sys.argv[1]!='sum':
        k=int(sys.argv[1]); json.dump([one(j) for j in J[k::3]],open(f'inject{k}.json','w')); sys.exit()
    R=json.load(open('inject0.json'))+json.load(open('inject1.json'))+json.load(open('inject2.json')); d=pd.DataFrame(R); d['best']=np.where(d.cm<d.cp,d.mm,d.mp); d['ds']=d.cp-d.cm; d['d25']=d.c25-np.minimum(d.cm,d.cp)
    for k,q in d.groupby(['nb','sgn','M']): print(k,len(q),'best M 16/50/84',np.percentile(q.best,[16,50,84]).round(2),'chi2(+)-chi2(-)',np.percentile(q.ds,[16,50,84]).round(1),'sign right',(np.sign(q.ds)==-k[1]).mean().round(2),'M<2.5 excluded at 9 and best>2.5:',((q.d25>9)&(q.best>2.5)).sum())
