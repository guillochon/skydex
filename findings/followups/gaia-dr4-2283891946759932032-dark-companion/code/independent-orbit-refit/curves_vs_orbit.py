import sys
import combined as comb;from combined import *
import pandas as pd
raw['w']+=.0533*raw['pf'];G=gaia_data(raw);A=combo(raw,('ps1','ztf'));gr=~A.isg
def lsq(X,y,s,w=None):
    X=X/s[:,None];y=y/s;H=X.T@X+(0 if w is None else np.diag(1/np.asarray(w)**2));b=np.linalg.solve(H,X.T@y);return ((y-X@b)**2).sum()+(0 if w is None else ((b/np.asarray(w))**2).sum()),b
sg=np.hypot(A.sig,np.where(A.isg,.1,0))
print('all data single star',lsq(np.column_stack([A.L,A.pf]),A.y,sg,list(A.wid)+[10])[0])
for n in(2,3,4,5,6):
    ex=np.column_stack([v for k in range(2,n+1) for v in(A.ce*A.t**k,A.cn*A.t**k)]);print('poly',n,round(lsq(np.column_stack([A.L,A.pf,ex]),A.y,sg,list(A.wid)+[10]+[1e3]*ex.shape[1])[0],1))
from scipy.optimize import minimize
def c2(q,D,s):
    P,e,tp=np.exp(q[0]),q[1],q[2]
    if not(.5<P<300 and 0<=e<.97):return 1e9
    E=kep(2*np.pi*(D.t-tp)/P,e);X=np.cos(E)-e;Y=np.sqrt(1-e*e)*np.sin(E);return lsq(np.column_stack([D.L,D.pf,X*D.cn,X*D.ce,Y*D.cn,Y*D.ce]),D.y,s,list(D.wid)+[10]+[1e3]*4)[0]
best=min((minimize(c2,[np.log(P),e,2.6],args=(A,sg),method='Nelder-Mead',options=dict(maxiter=900)) for P in(5,7.5,12) for e in(.3,.6)),key=lambda r:r.fun);print('orbit all',best.fun,np.exp(best.x[0]),best.x[1:],'ndata',len(A.y))
# Held out: Gaia-only prediction for the ground seasons (posterior predictive), versus straight line & cubic from Gaia
rng=np.random.default_rng(1);z=np.load('post_gaia.npz')['s'].reshape(-1,9);z=z[rng.choice(len(z),1500,replace=False)]
def pred(th):
    r=G.y-signal(th,G);iv=1/(G.sig**2+np.exp(th[:,8])[:,None]**2);H=np.einsum('ni,ij,ik->njk',iv,G.L,G.L);b=np.einsum('ni,ni,ij->nj',iv,r,G.L);C=np.linalg.inv(H);m=np.einsum('njk,nk->nj',C,b)
    S=np.linalg.cholesky(C);m=m+np.einsum('njk,nk->nj',S,rng.normal(size=m.shape));Dg=Data(A.t[gr],A.ce[gr],A.cn[gr],A.pf[gr],0,0,0,0,0);return signal(th,Dg)+m@A.L[gr][:,:4].T
p=pred(z);y=A.y[gr];s=A.sig[gr];off=A.L[gr][:,4:];C=np.diag(s**2)+(off*np.array(A.wid[4:])**2)@off.T;iC=np.linalg.inv(C)
d=y-p;ch=np.einsum('ni,ij,nj->n',d,iC,d);print('Gaia orbit posterior -> ground chi2 pct',np.percentile(ch,[1,5,16,50,84]).round(1),'n',len(y))
_,b=lsq(np.column_stack([G.L,G.pf]),G.y,G.sig);yy=A.L[gr][:,:4]@b[:4]+A.pf[gr]*b[4];print('single-star from Gaia -> ground chi2',(y-yy)@iC@(y-yy))
# marginal-likelihood weighted masses: reweight gaia posterior by ground data = consistency check of 'all'
w=np.exp(-.5*(ch-ch.min()));w/=w.sum();m=np.exp(z[:,3]);o=np.argsort(m);print('reweighted M2',np.interp([.16,.5,.84],np.cumsum(w[o]),m[o]),'neff',1/(w*w).sum())
