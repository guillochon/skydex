"""Phase model comparison with existing data. Common phase across bands (+Gaia clock offset fitted optional)."""
import numpy as np
from tim import *
from scipy.optimize import minimize
def basis(b,ph,nh):
    t,y,e,bl=b;X=[]
    for h in range(1,nh+1): X+= [np.cos(2*np.pi*h*ph),np.sin(2*np.pi*h*ph)]
    X=np.array(X)
    for j in np.unique(bl):
        m=bl==j;X[:,m]-=np.average(X[:,m],axis=1,weights=e[m]**-2.)[:,None]
    return X/e,y/e
def gain(B,S,ph):  # shared phase: fit common harmonic-1 phase, amplitude per band
    # A_b * cos(ph - p0): maximize over p0 on analytic grid
    C=[]
    for k,b in B.items():
        X,y=basis(b,ph(b[0],k),1);G=X@X.T/S[k];v=X@y/S[k];C.append((G,v))
    p=np.linspace(0,2*np.pi,181);u=np.array([np.cos(p),np.sin(p)]);tot=0
    for G,v in C:
        num=v@u;tot=tot+np.where(num>0,num,0)**2/np.einsum('ij,ik,kj->j',u,G,u)
    return tot.max(),p[tot.argmax()]/2/np.pi
if __name__=='__main__':
    B=load();S=np.load('scale.npy',allow_pickle=True).item();B={k:v for k,v in B.items() if not k.startswith('PS1')}
    def fit(keys,x0,order,gridf,gridfd,gridfdd=[0]):
        b={k:B[k] for k in keys};best=(-1,)
        f=lambda x:-gain(b,S,lambda t,k:289.631*t+x[0]*1e-3*t+.5*x[1]*1e-6*t*t+(x[2] if len(x)>2 else 0)*1e-9*t**3/6)[0]
        R=[]
        for a in gridf:
            for c in gridfd:
                for d in gridfdd: 
                    x=[a,c]+([d] if order==3 else []);R.append((f(x),x))
        R.sort(key=lambda r:r[0]);out=[]
        for r in R[:6]:
            m=minimize(f,r[1],method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-3,initial_simplex=[r[1]]+[[r[1][j]+(.02 if j==i else 0) for j in range(len(r[1]))] for i in range(len(r[1]))]));out.append((m.fun,tuple(np.round(m.x,4))))
        return sorted(set(out))[:3]
    Z=['ZTF g','ZTF r'];A=['ATLAS c','ATLAS o'];G=['Gaia G']
    gf=np.arange(-.3,.3,.02);gd=np.arange(.3,1.2,.02)
    for nm,k in (('ZTF',Z),('ZTF+ATLAS',Z+A),('ZTF+Gaia',Z+G),('all',Z+A+G)):
        print(nm,'quad',fit(k,0,2,gf,gd),flush=True)
    for nm,k in (('ZTF',Z),('ZTF+ATLAS',Z+A),('all',Z+A+G)):
        print(nm,'cubic',fit(k,0,3,np.arange(-.1,.2,.05),np.arange(.4,1.,.05),np.arange(-.6,.61,.05)),flush=True)
