import numpy as np,sys;sys.path.insert(0,'s')
from xpfit import *
O=rows(sys.argv[1] if len(sys.argv)>1 else 'gdl/EPOCH_SPECTRUM_XP.votable')
gs=np.unique(np.round([o[0] for o in O]))
def fit(D,z,fwk,lam0=656.3):
    Y,E,R,B=D;best=None
    for T in(4000,5000,6000,8000,10000,15000):
        lam=lam0*(1+z);sg=max(lam*fwk/2.998e5/2.355,1.5);G=np.exp(-.5*((cen-lam)/sg)**2);G/=G.sum()*4*10 # unit flux per A
        A=np.c_[np.array([R@(bbf(T)*u**j) for j in range(4)]).T,R@G,B]/E[:,None]
        C=np.linalg.pinv(A.T@A);c=C@(A.T@(Y/E));x=((Y/E-A@c)**2).sum()
        if best is None or x<best[0]:
            cont=sum(c[j]*np.interp(lam,cen,bbf(T)*u**j) for j in range(4));s=max(1,x/(len(Y)-A.shape[1]))**.5
            best=(x,c[4]/cont/(1+z),C[4,4]**.5*s/cont/(1+z))
    return best
for G in gs:
    D=stack([o for o in O if round(o[0])==G]);print('day',round(G-2160.8),end=' ')
    for z in(.045,.172):
        for fw in(500,3000,10000):
            b=fit(D,z,fw);print(f'z{z} v{fw}: EW={b[1]:.0f}+-{b[2]:.0f}A',end=' | ')
    print()
