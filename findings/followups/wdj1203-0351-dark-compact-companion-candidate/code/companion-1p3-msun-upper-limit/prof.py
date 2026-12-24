"""Best chi2 at fixed companion mass and at fixed period for a data set."""
import os;os.environ['OMP_NUM_THREADS']='1'
from orbit import *;from scipy.optimize import least_squares
def polish(F,b,fix,n=120):
    lo=np.array([-.3,-.975,-.975,-20,-1,-5,-1.5,3,.4]);hi=np.array([3.2,.975,.975,20,1,5,2.2,25,1.3]);ix=[i for i in range(9) if i not in fix]
    def f(q):th=b.copy();th[ix]=q;return np.r_[F.res(th)[0],(th[8]-M1)/EM1,50*max(0,th[1]**2+th[2]**2-.95)]
    x0=np.clip(b[ix],lo[ix]+1e-6,hi[ix]-1e-6);s=least_squares(f,x0,bounds=(lo[ix],hi[ix]),x_scale='jac',max_nfev=n);th=b.copy();th[ix]=s.x;return 2*s.cost,th
def profile(F,S,k,grid):
    """walk outward from the best solutions, carrying the solution along the grid in both directions"""
    out={}
    for sweep in(grid,grid[::-1]):
        P=[t.copy() for c,t in S[:3]]
        for v in sweep:
            z=[]
            for b in P:
                b=b.copy();b[k]=v
                try:z.append(polish(F,b,[k]))
                except Exception:pass
            z.sort(key=lambda q:q[0]);P=[t for c,t in z[:3]]
            if v not in out or z[0][0]<out[v][0]:out[v]=z[0]
    return out
