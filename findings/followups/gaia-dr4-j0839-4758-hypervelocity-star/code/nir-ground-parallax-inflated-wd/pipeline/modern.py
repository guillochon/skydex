from pmfit import *
from pm import load2
for f,b in [('dec/f0240356f9012f87e438717f892205db.fits','i'),('dec/ddd840f1ed8f535433020defb3f6a59b.fits','i'),('dec/18cdfb3b7960e2b8613028564b999928.fits','r')]:
    a,w=load2(f);x,y=w.world_to_pixel_values(*prop(2018.3))
    def F(X,Y):
        X=float(X);Y=float(Y);bb=bkg(a,X,Y,14,26)[0];q,A=ap(a,X,Y,3.);return q-bb*A
    ft=F(x[i0],y[i0]);r=[]
    for ep1 in(1976.991,1979.175,1991.104):
        dt=ep1-2017.5;X,Y=w.world_to_pixel_values(g['ra'][i0]+g['pmra'][i0]*dt/3.6e6/cd,g['dec'][i0]+g['pmdec'][i0]*dt/3.6e6);r.append(F(X,Y)/ft)
    rng=np.random.default_rng(1);tr=cKDTree(np.c_[x,y]);B=[]
    while len(B)<150:
        p=rng.uniform(60,min(a.shape)-60,2)
        if tr.query(p)[0]>14:B.append(F(*p)/ft)
    print(b,'flux at 1976/1979/1991 positions / target',np.round(r,3),'blank sd %.3f'%(1.4826*np.median(abs(np.array(B)-np.median(B)))))
