from deb import *
from collections import defaultdict
S=[s for s in load()]
N=defaultdict(list)
for s in S: N[(int(s['mjd']),s['band'])].append(s)
ra0=A[0];de0=A[1]
def off(s,e,n): return pix(s,ra0+e/3600/C,de0+n/3600)
sepE,sepN=(B[0]-A[0])*C*3600,(B[1]-A[1])*3600
def fit(L,posl,half=11):
    # joint linear fit, common fluxes, per-visit background; returns flux,cov,chi2,n
    k=len(posl);M=np.zeros((k,k));b=np.zeros(k);c0=0;n=0
    for s in L:
        cx,cy=off(s,sepE/2,sepN/2);yy,xx=np.mgrid[:s['im'].shape[0],:s['im'].shape[1]]
        m=(np.hypot(xx-cx,yy-cy)<half)&np.isfinite(s['im'])&(s['var']>0)
        T=np.array([psfat(s,*off(s,*p))[m] for p in posl]);W=1/s['var'][m];d=s['im'][m]
        mu=(d*W).sum()/W.sum();d=d-mu;T=T-((T*W).sum(1)/W.sum())[:,None]
        M+=(T*W)@T.T;b+=(T*W)@d;c0+=(d*d*W).sum();n+=m.sum()-1
    cov=np.linalg.inv(M);f=cov@b;return f,cov,c0-f@b,n-k
if __name__=='__main__':
    print('mjd band n | A eA  B eB rho chi2/dof | one-source dchi2 | shift-fit A B dE dN')
    for k in sorted(N):
        L=N[k];f,c,x,n=fit(L,[(0,0),(sepE,sepN)]);e=np.sqrt(np.diag(c)*max(x/n,1))
        g=minimize(lambda p:fit(L,[tuple(p)])[2],[sepE/2,sepN/2],method='Nelder-Mead',options=dict(xatol=.003,fatol=.1,maxiter=80))
        q=minimize(lambda p:fit(L,[(p[0],p[1]),(p[0]+sepE,p[1]+sepN)])[2],[0,0],method='Nelder-Mead',options=dict(xatol=.003,fatol=.1,maxiter=80));fq=fit(L,[tuple(q.x),(q.x[0]+sepE,q.x[1]+sepN)])[0]
        print(k,len(L),'|',f.round(0),e.round(0),round(c[0,1]/np.sqrt(c[0,0]*c[1,1]),2),round(x/n,2),'|',round(g.fun-x,1),g.x.round(2),'|',fq.round(0),q.x.round(3),round(x-q.fun,1),flush=True)
