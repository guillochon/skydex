"""Is the dip periodic? Compare Gaussian processes on r+g fluxes in the event: OU (aperiodic) vs OU + periodic; simulate null for calibration.
Kernel-free part: envelope = cubic; band offset."""
import pandas as pd,numpy as np,sys
from scipy.optimize import minimize
import os;z=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),"ztf_epochs.csv"));z=z[z.source=="target"];b=z[(z.catflags==0)&~z.mjd.between(59126,59193)].groupby("oid").mag.median();z["d"]=z.mag-z.oid.map(b)
q=z[z.mjd.between(59129,59190)&(z.catflags==0)&(z.field==641)].sort_values("mjd");g=(q.filtercode=="zg").values
t=q.mjd.values;y=(1-10**(-.4*q.d)).values;e=np.hypot(q.magerr.values/1.0857*(1-y),.01)
x=(t-59160)/30;A=np.c_[x**0,x,x**2,x**3,g*1.];D=abs(t[:,None]-t[None])
def ll(K,yy):   # marginal over linear terms
    L=np.linalg.cholesky(K+np.diag(e**2));Ai=np.linalg.solve(L,A);yi=np.linalg.solve(L,yy);c=np.linalg.lstsq(Ai,yi,rcond=None)[0];return -.5*((yi-Ai@c)**2).sum()-np.log(np.diag(L)).sum()-.5*np.linalg.slogdet(Ai.T@Ai)[1]
taus=[.15,.4,1,2,4,8];amps=[.06,.08,.1,.13,.17]
def null(yy): return max((ll(a*a*np.exp(-D/s),yy),a,s) for a in amps for s in taus)
f=np.arange(.08,.505,1/60/6)        # one alias zone (periods 2-12.5 d); f and 1.0027-f are nearly equivalent
def per(yy):
    best=(-1e9,)
    for a in(.05,.08,.12):
        for s in(.02,.05,.08):
            for ff in f:
                K=a*a*np.cos(2*np.pi*ff*D)+s*s*np.exp(-D/1.);v=ll(K,yy)
                if v>best[0]: best=(v,a,s,1/ff)
    return best
if __name__=="__main__":
    n=null(y);p=per(y);print("null",n,"per",p,"dlnL",p[0]-n[0],flush=True)
    rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1);L=np.linalg.cholesky(n[1]**2*np.exp(-D/n[2])+np.diag(e**2));mu=A@np.linalg.lstsq(A,y,rcond=None)[0];o=[]
    import time;T=time.time()
    while time.time()-T<40: s=mu+L@rng.standard_normal(len(t));o.append(per(s)[0]-null(s)[0])
    o=np.array(o);print("sims",len(o),"p",np.mean(o>=p[0]-n[0]),np.percentile(o,[50,90,95]).round(2))
