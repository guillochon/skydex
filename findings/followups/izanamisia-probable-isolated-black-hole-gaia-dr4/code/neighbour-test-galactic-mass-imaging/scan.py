import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from model import *
from scipy.optimize import least_squares
import json,time
F=Fit(); T=time.time()
def best(F,sgn,nb=None,lum=False,gfix=None,n=16,seed=0,gmax=.5,dmax=400,res=90.):
    r=np.random.default_rng(seed); B=None
    nd=8 if nb else 6
    lo=np.array([-60,.05 if sgn>0 else -1.5,np.log(50),-.8,-.8,0,-dmax,-dmax][:nd],float);hi=np.array([60,1.5 if sgn>0 else -.05,np.log(300),.8,.8,gmax,dmax,dmax][:nd],float)
    fun=lambda x:np.concatenate(F.parts(x,nb=nb,lum=lum,res=res)[:2])
    for i in range(n):
        x=np.array([r.normal(8,5),sgn*r.uniform(.4,.75),np.log(r.uniform(85,125)),r.normal(0,.12),r.normal(0,.12),r.uniform(.005,.2),*(r.normal(0,90,2))][:nd])
        x=np.clip(x,lo+1e-6,hi-1e-6)
        try: q=least_squares(fun,x,bounds=(lo,hi),x_scale=np.array([3,.05,.05,.03,.03,.05,40,40][:nd]),max_nfev=150)
        except Exception as e: continue
        if B is None or q.cost<B.cost: B=q
    cp_,ca,c=F.chi(B.x,nb=nb,lum=lum,res=res); return B.x,cp_,ca,c
def show(t,o):
    x,a,b,c=o; p=np.hypot(x[3],x[4]); print(f'{t:26s} chi_ph {a:7.2f} chi_as {b:7.2f} tot {a+b:7.2f} t0 {x[0]:.1f} u0 {x[1]:.3f} tE {np.exp(x[2]):.1f} piN {x[3]:.3f} piE {x[4]:.3f} g {x[5]:.3f} thE {c[5]:.2f} M {c[5]/KAPPA/p:.2f} piS {c[2]:.3f}', 'nb d %.0f PA %.0f'%(np.hypot(x[6],x[7]),np.degrees(np.arctan2(x[6],x[7]))%360) if len(x)>6 else '',flush=True)
if __name__=='__main__':
    o=best(F,-1); show('u0- raw',o)
    rp,ra,_=F.parts(o[0]); mp=np.abs(rp)<5*np.median(np.abs(rp))*1.48; ma=np.abs(ra)<5*np.median(np.abs(ra))*1.48
    print('clip',(~mp).sum(),(~ma).sum()); F=Fit(mp=mp,ma=ma); o=best(F,-1)
    kp=np.sqrt(o[1]/(mp.sum()-7));ka=np.sqrt(o[2]/(ma.sum()-6)); print('scales',kp,ka)
    json.dump(dict(kp=float(kp),ka=float(ka),mp=mp.tolist(),ma=ma.tolist()),open('scale.json','w')); F=Fit(ef=ef*kp,ew=ew*ka,mp=mp,ma=ma)
    for s in (-1,1):
        show(f'u0 {s:+d} pure',best(F,s)); show(f'u0 {s:+d} lum',best(F,s,lum=True))
        show(f'u0 {s:+d} nb photocentre',best(F,s,nb='photocentre',n=24)); show(f'u0 {s:+d} nb lsf',best(F,s,nb='lsf',n=40)); print(round(time.time()-T))
