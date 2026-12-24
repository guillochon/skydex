"""ASAS-SN V and g: light-curve templates and polynomial timing fits (degree 1 to 4). Writes tpl.npz."""
from lib import *
from scipy.optimize import least_squares
W=P0*1440
def dum(g): return pd.get_dummies(g).to_numpy(float)
V=asassn('V'); G=asassn('g'); 
# joint shape: separate V,g templates + one O-C(t) = a+b u+c u^2 (+d u^3), modern only
u=lambda t:yr(t)-2020
def model(ds,deg):
    # ds list of (df, nh). params poly deg>=1 ; linear part solved
    def res(p,full=False,rw=None):
        out=[];co=[]
        for i,(d,nh) in enumerate(ds):
            oc=sum(p[k]*u(d.t)**(k+1) for k in range(deg)); A=np.c_[dum(d.g),X(d.t-oc/1440,P0,nh)]; w=rw[i]
            b=np.linalg.lstsq(A*w[:,None],d.m.to_numpy()*w,rcond=None)[0]; r=(d.m.to_numpy()-A@b)*w; out.append(r); co.append(b[-2*nh:])
        return (out,co) if full else np.concatenate(out)
    rw=[1/np.hypot(d.e.to_numpy(),.03) for d,_ in ds]; p=np.r_[10,-2.4,np.zeros(8)][:deg]
    for it in range(4):
        s=least_squares(res,p,kwargs=dict(rw=rw),x_scale=np.array([1,.3,.05,.01,.01])[:deg]); p=s.x; out,co=res(p,True,rw)
        rw=[w0/np.maximum(1.4826*np.median(abs(r)),1e-9)/np.sqrt(1+(r/2/(1.4826*np.median(abs(r))))**2) for w0,r in zip(rw,out)]
    cov=np.linalg.inv(s.jac.T@s.jac)*2*s.cost/(len(s.fun)-deg)
    return p,np.sqrt(np.diag(cov)),co,2*s.cost
for deg in(1,2,3,4): p,e,co,c=model([(V,4),(G,4)],deg); print('modern deg',deg,np.round(p,2),np.round(e,2),'chi2',round(c,1))
p,e,co,c=model([(V,4),(G,4)],2)
TV,TG=co
sh=lambda co:(np.arctan2(co[5],co[1])/(4*np.pi)*W)
print('V-g 2f phase offset min',sh(TV)-sh(TG)); np.savez('tpl.npz',V=TV,G=TG,p=p)
