# controls for the Rubin split: injected pairs, wrong position angles, blank pairs; night-band groups with >=6 stamps
from deb2 import *
import copy
rng=np.random.default_rng(1);truth=(sepE,sepN)
# inject at offsets clear of the pair inside the 6" stamp
out=[]
for k in [q for q in sorted(N) if len(N[q])>=6]:
    L=N[k];f,c,x,n=fit(L,[(0,0),truth]);res=[]
    for ang in range(0,360,45):
        oe,on=1.7*np.sin(np.radians(ang)),1.7*np.cos(np.radians(ang));oe+=sepE/2;on+=sepN/2-sepN/2
        L2=[]
        for s in L:
            t=dict(s);base=s['im']-f[0]*psfat(s,*off(s,0,0))-f[1]*psfat(s,*off(s,*truth))
            t['im']=base+f[0]*psfat(s,*off(s,oe,on))+f[1]*psfat(s,*off(s,oe+sepE,on+sepN));t['im0']=base;L2.append(t)
        def fitat(L):
            K=np.zeros((2,2));b=np.zeros(2)
            for s in L:
                cx,cy=off(s,oe+sepE/2,on+sepN/2);yy,xx=np.mgrid[:s['im'].shape[0],:s['im'].shape[1]];m=(np.hypot(xx-cx,yy-cy)<8)&(s['var']>0)&np.isfinite(s['im'])
                T=np.array([psfat(s,*off(s,oe,on))[m],psfat(s,*off(s,oe+sepE,on+sepN))[m]]);W=1/s['var'][m];d=s['im'][m];d=d-(d*W).sum()/W.sum();T=T-((T*W).sum(1)/W.sum())[:,None];K+=(T*W)@T.T;b+=(T*W)@d
            return np.linalg.solve(K,b),np.sqrt(np.diag(np.linalg.inv(K)))
        r,e=fitat(L2);res.append((r-f)/1);er=e
    res=np.array(res);print(k,'true',f.round(0),'mean bias',res.mean(0).round(0),'scatter',res.std(0,ddof=1).round(0),'formal err',er.round(0),flush=True)
    chi=[]
    for pa in range(0,360,30):
        p=np.radians(188.1+pa);se,sn=.818*np.sin(p),.818*np.cos(p);me,mn=sepE/2,sepN/2
        chi.append(fit(L,[(me-se/2,mn-sn/2),(me+se/2,mn+sn/2)])[2]-x)
    print('   dchi2 of same-size pair rotated by 0,30..330 deg',np.round(chi,0))
