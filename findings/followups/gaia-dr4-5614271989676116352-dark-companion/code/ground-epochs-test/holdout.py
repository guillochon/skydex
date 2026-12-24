"""Does the Gaia-only orbit predict the new ground positions? Same score for control stars against their own Gaia straight-line tracks."""
from combined import *;import predict as pr
R,_=new();n=len(R);C=np.diag(np.r_[R.ex,R.ey]**2);O=np.kron(np.eye(2),np.ones((n,n)))*1.5**2;iC=np.linalg.inv(C+O);y=np.r_[R.x,R.y];c2=lambda d:np.einsum('ni,ij,nj->n',d,iC,d)
G=joint(raw,[]);_,b=lsq(G);pa,pd_=pf(R.t.values);t=R.t.values-2017.5;s=np.r_[b[0]+b[2]*t+b[4]*pa,b[1]+b[3]*t+b[4]*pd_];print('ground values',2*n,'single-star Gaia track chi2',c2((y-s)[None]).round(1))
z=np.load('post_gaia.npz')['s'].reshape(-1,9);z=z[np.random.default_rng(3).choice(len(z),5000,replace=False)];e,nn=pr.pred(z,R.t.values);c=c2(y-np.hstack([e,nn]));print('Gaia orbit draws chi2 pct 1,5,16,50',np.percentile(c,[1,5,16,50]).round(1),'min',c.min().round(1))
for k in(3,4,5):
    f=lambda ce,cn,T:np.column_stack([v for j in range(2,k+1) for v in(ce*(T/3)**j,cn*(T/3)**j)]);_,b=lsq(G,f(G.ce,G.cn,G.t));m=len(b)-5;T=np.r_[t,t];o,q=np.r_[np.ones(n),np.zeros(n)],np.r_[np.zeros(n),np.ones(n)];print('Gaia poly',k,'extrapolated chi2',c2((y-s*0-np.column_stack([o,q,T*o,T*q,np.r_[pa,pd_],f(o,q,T)])@b)[None]).round(0))
w=np.exp(-.5*(c-c.min()));w/=w.sum();M=np.exp(z[:,3]);o=np.argsort(M);print('reweighted mass',np.interp([.025,.16,.5,.84,.975],np.cumsum(w[o]),M[o]).round(1),'neff',(1/(w*w).sum()).round(0))
E=pd.read_csv('epochs.csv');T=pd.read_csv('target_epochs.csv').set_index('grp');E=E[~E.grp.str.startswith('vvvx')&(E.star!=5614271989676116352)];E=E.join(T[['ex','ey','mx','my']],on='grp');E['c']=((E.x-E.mx)/E.ex)**2+((E.y-E.my)/E.ey)**2
q=E.groupby('star').agg(k=('c','size'),c=('c','sum'));q=q[q.k>=6];r=(q.c/q.k/2);print('controls',len(q),'chi2 per value pct 50 84 95 max',np.percentile(r,[50,84,95,100]).round(2));print('target single per value',(c2((y-s)[None])/2/n).round(2))
e24=E[E.grp=='decam_2024.3'];d=np.hypot((e24.x-e24.mx),(e24.y-e24.my));print('2024 controls beyond 19 mas E:',(abs(e24.x-e24.mx)>17).sum(),'of',len(e24))
