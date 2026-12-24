"""The three CFHT images against the Gaia-only prediction and against straight-line motion."""
from mass import *;import predict as pr
d,_=cfht();T=d.t.values;z=pr.draws(3000);e,n=pr.pred(z,T);se,sn,b=pr.single(T);X=np.column_stack([pr.G.L,pr.G.pf]);Cb=np.linalg.inv((X/pr.G.sig[:,None]).T@(X/pr.G.sig[:,None]))
for ax,ln,o in(('x',se,e),('y',sn,n)):
    s=d['e'+ax].values
    for k,t in enumerate(T):print(ax,'%.3f measured %.1f +- %.1f line %.1f orbit %.1f (%.1f %.1f)'%(t,d[ax].iloc[k],s[k],ln[k],*np.percentile(o[:,k],[50,16,84])))
def chi(dx,dy,sh=3.):return sum(r@np.linalg.solve(np.diag(s**2)+sh**2,r) for r,s in((dx,d.ex.values),(dy,d.ey.values)))
print('chi2 of 6 values: line %.1f'%chi(d.x-se,d.y-sn),'median orbit %.1f'%chi(d.x-np.median(e,0),d.y-np.median(n,0)),'orbit draws',np.percentile([chi(d.x-e[i],d.y-n[i]) for i in range(1500)],[16,50,84]).round(1))
W=1/(d.ey.values**2);m=lambda r:(r*W).sum()/W.sum();print('mean north offset from the line %.1f, from the orbit %.1f, error %.1f'%(m(d.y-sn),m(d.y-np.median(n,0)),np.hypot(W.sum()**-.5,3.)),'expected offset %.1f'%m(np.median(n,0)-sn))
