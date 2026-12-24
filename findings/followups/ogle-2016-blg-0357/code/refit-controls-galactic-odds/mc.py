"""Ensemble sampling: flat in t0,u0,ln tE,piN,piE,blends; thE flat>0 and marginalised with the 5 astrometric parameters; astrometric jitter free.
Usage: mc.py tag sign noise(two|ou|white) useast(1/0) seed"""
import sys; sys.path.insert(0,'code')
from quiet import quiet; quiet()
from model import *
import emcee,time
from scipy.special import log_ndtr
NOI=dict(two=dict(jo=.00225,a=.0043**2,tau=1.14,jg=.0047,b=.00246**2,taub=74.),ou=dict(jo=.0027,a=.0047**2,tau=2.6,jg=.0047),white=dict(jo=.0061,jg=.0047))
tag,sgn,noi,ast,seed=sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),int(sys.argv[5])
EF=float(sys.argv[7]) if len(sys.argv)>7 else 1.
F=Fit(**NOI[noi]); rng=np.random.default_rng(seed); np.random.seed(seed)
def lp(v):
    x=v[:7]
    if np.any(x<LO)|np.any(x>HI)|(x[1]*sgn<=0)|(v[7]<np.log(.005))|(v[7]>np.log(.5)): return -np.inf,0,0
    ro,rg=F.phot(x); l=-.5*(ro@ro+rg@rg)-.5*((max(-x[5],0)/.02)**2+(max(-x[6],0)/.02)**2)   # tiny negative blend allowed
    if not ast: return l,0,0
    F.ja=np.exp(v[7]); W=1/np.hypot(ew*EF,F.ja); M=np.c_[M5,F.kern(x)]*W[:,None]; C=M.T@M; c=np.linalg.solve(C,M.T@(w*W)); r=w*W-M@c; s=np.linalg.inv(C)[5,5]**.5
    l+=-.5*r@r+np.log(W).sum()-.5*np.linalg.slogdet(C)[1]+log_ndtr(c[5]/s)
    return (l if np.isfinite(l) else -np.inf),c[5],s
S=[[4.7,-.2535,4.036,-.017,.104,.034,.038],[4.9,.238,4.036,.004,.10,.04,.04]][sgn>0]
if not ast: S=best(F,sgn,False,n=6,seed=seed)[1]
nw=40; p0=np.r_[S,np.log(.05)]+rng.normal(size=(nw,8))*np.array([.15,.01,.015,.03,.01,.01,.01,.4]); p0[:,1]=sgn*np.abs(p0[:,1])
mv=[(emcee.moves.DEMove(),.8),(emcee.moves.DESnookerMove(),.2)]
s=emcee.EnsembleSampler(nw,8,lp,moves=mv,blobs_dtype=[('th',float),('s',float)]); t=time.time()
for _ in s.sample(p0,iterations=6000):
    if s.iteration%250==0 and time.time()-t>float(sys.argv[6] if len(sys.argv)>6 else 70): break
n=s.iteration; X=s.get_chain(discard=n//4,thin=5,flat=True); B=s.get_blobs(discard=n//4,thin=5,flat=True); tau=s.get_autocorr_time(quiet=True,tol=0)
p=np.hypot(X[:,3],X[:,4]); from scipy.stats import truncnorm
th=truncnorm.rvs(-B['th']/B['s'],np.inf,B['th'],B['s'],random_state=seed) if ast else np.zeros(len(X)); M=th/KAPPA/p
np.savez(f'mc_{tag}.npz',X=X,th=th,M=M,lnp=s.get_log_prob(discard=n//4,thin=5,flat=True))
f=lambda v:' '.join('%.3f'%z for z in np.percentile(v,[2.5,16,50,84,97.5]))
print('lnZ approx %.2f'%(s.get_log_prob().max()+.5*np.linalg.slogdet(np.cov(X.T))[1]));print(f'{tag} n {n} tau {tau.max():.0f} max lnp {s.get_log_prob().max():.1f}\n piN {f(X[:,3])}\n piE {f(X[:,4])}\n |pi| {f(p)}\n thE {f(th)}\n M {f(M)}  P(M<.5) {np.mean(M<.5):.3f} P(>1.38) {np.mean(M>1.38):.3f}\n tE {f(np.exp(X[:,2]))}\n gI {f(X[:,5])}\n gG {f(X[:,6])}\n jit {f(np.exp(X[:,7]))}',flush=True)
