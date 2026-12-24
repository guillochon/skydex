"""Independent evidence check: fit a Gaussian mixture to a run's posterior in unit-cube logit space, then importance-sample.
usage: pool.py out_name run1 run2 ...   (runs share model and priors; likelihood called afresh)"""
import os,sys,json
for v in ('NUMEXPR_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
import numpy as np,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import models as m; from scipy.special import logit,expit,logsumexp; from scipy.stats import multivariate_t,multivariate_normal as mvn
FD=os.path.join(m.ROOT,'out','fits')
def cube(F,X):
    U=np.empty_like(X)
    for i,n in enumerate(F.names):
        x=X[:,i]
        if n=='z': U[:,i]=np.interp(x,m.ZG,F.zc); continue
        if n=='lnsys': U[:,i]=(x-np.log(.01))/np.log(50); continue
        k,a,b=F.free[n]
        U[:,i]={'lin':lambda:(x-a)/(b-a),'log':lambda:np.log(x/a)/np.log(b/a),'avexp':lambda:(1-np.exp(-x/a))/(1-np.exp(-b/a)),'kroupa':lambda:np.interp(x,m._m,m._c)}[k]()
    return np.clip(U,1e-9,1-1e-9)
if __name__=='__main__':
    out,runs=sys.argv[1],sys.argv[2:]; N=int(os.environ.get('NIS',20000)); K=int(os.environ.get('K',12)); rng=np.random.default_rng(3)
    J=json.load(open(f'{FD}/{runs[0]}.json'))['job']; m.BASE.update(J.get('base',{}))
    F=m.Fit(J['model'],zprior=J.get('zprior','host'),path=os.path.join(m.ROOT,J.get('data','data/phot.csv')),bands=J.get('bands'),tag=out,cap=J.get('cap'))
    Y=[]
    for r in runs:
        d=np.load(f'{FD}/{r}.npz',allow_pickle=True); i=rng.choice(len(d['w']),4000,p=d['w']); Y.append(logit(cube(F,d['samples'][i])))
    Y=np.vstack(Y); Y0=Y; D=Y.shape[1]; hist=[]; IT=int(os.environ.get('IT',5)); NF=int(os.environ.get('NF',4*N))
    def mix(Y,K):
        n=len(Y); s0=Y.std(0); C=Y[rng.choice(n,K,False)]; S=np.array([np.diag(s0**2)]*K); P=np.ones(K)/K
        for _ in range(120):
            L=np.array([np.log(P[k])+mvn.logpdf(Y,C[k],S[k],allow_singular=True) for k in range(K)]).T; R=np.exp(L-logsumexp(L,1)[:,None]); nk=R.sum(0)+1e-6; P=nk/nk.sum()
            C=(R.T@Y)/nk[:,None]; S=np.array([((R[:,k,None]*(Y-C[k])).T@(Y-C[k]))/nk[k]+np.diag(1e-3*s0**2) for k in range(K)])
        return P/P.sum(),C,S
    for it in range(IT+1):   # adaptive (population) importance sampling: refit the proposal, then one long final pass that alone is reported
        n=NF if it==IT else N; P,C,S=mix(Y,K); c=rng.choice(K,n,p=P); X=np.empty((n,D))
        for k in range(K):
            j=c==k
            if j.any(): X[j]=multivariate_t.rvs(C[k],S[k]*1.2,df=8,size=j.sum(),random_state=rng).reshape(-1,D)
        q=logsumexp([np.log(P[k])+multivariate_t.logpdf(X,C[k],S[k]*1.2,df=8) for k in range(K)],0)
        U=np.clip(expit(X),1e-12,1-1e-12); T=np.array([F.prior(u) for u in U]); ll=np.array([F.like(t) for t in T]); lw=ll+np.sum(np.log(U)+np.log1p(-U),1)-q; lw[ll<-1e200]=-np.inf
        lz=logsumexp(lw)-np.log(n); w=np.exp(lw-logsumexp(lw)); ess=1/np.sum(w**2); print(it,n,round(lz,2),'ess',round(ess,1),'maxL',round(ll.max(),2),flush=True); hist.append([n,float(lz),float(ess)])
        if it<IT:
            wt=np.minimum(w,np.sort(w)[-60]); wt/=wt.sum(); Y=np.vstack([Y0[rng.choice(len(Y0),3000)],X[rng.choice(n,9000,p=wt)]+0*D]); Y+=rng.normal(size=Y.shape)*Y0.std(0)*.02
    N=n; pp=rng.permutation(N); b=[logsumexp(lw[a])-np.log(N/20) for a in np.array_split(pp,20)]
    pk=json.load(open(f'{FD}/{runs[0]}.json'))['prior_ok']; o=dict(runs=runs,logz=float(lz-np.log(pk)),err=float(np.sqrt(max(1/ess-1/N,0))),batch_sd=float(np.std(b)/20**.5),hist=hist,maxlogl=float(ll.max()),best=dict(zip(F.names,map(float,T[np.argmax(ll)]))),ess=float(ess),wmax=float(w.max()),N=N)
    print(out,o); json.dump(o,open(os.path.join(m.ROOT,'out',f'is_{out}.json'),'w')); np.savez_compressed(os.path.join(m.ROOT,'out',f'is_{out}.npz'),samples=T,w=w,logl=ll,names=F.names)
