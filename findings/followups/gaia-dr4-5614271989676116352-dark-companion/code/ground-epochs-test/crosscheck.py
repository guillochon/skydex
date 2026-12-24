"""My data through the finding's own (Sobol importance) sampler: checks my ensemble sampler."""
import sys;sys.path.insert(0,'../../../../code/gaia-dr4-5614271989676116352-dark-companion/');import fit_orbit as F;from combined import *
G=gaia_data(raw);R,_=new();n=len(R);pa,pd_=pf(R.t.values);t=R.t.values-2017.5;o,z=np.ones(n),np.zeros(n)
B=[dict(name='gaia',t=G.t,y=G.y,F=G.L,plx=G.pf,east=G.ce,north=G.cn,sig=np.hypot(G.sig,.06),U=np.zeros((len(G.t),1))),dict(name='new',t=np.r_[t,t],y=np.r_[R.x,R.y],F=np.column_stack([np.r_[o,z],np.r_[z,o],np.r_[t,z],np.r_[z,t]]),plx=np.r_[pa,pd_],east=np.r_[o,z],north=np.r_[z,o],sig=np.r_[R.ex,R.ey],U=1.5*np.column_stack([np.r_[o,z],np.r_[z,o]]))]
for nm,b in(('gaia',B[:1]),('gaia+new',B)):
    m=F.Model(b)
    for sd in(1,2):
        d=F.posterior(m,seed=sd,k=16);q=lambda v:np.round(F.quantiles(v,d['w']),2);print(nm,sd,'M2',q(d['m2']),'P',q(d['P']),'e',q(d['e']),'i',q(np.degrees(d['i'])),'plx',q(d['plx']),'neff',int(1/(d['w']@d['w'])),flush=True)
