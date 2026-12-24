"""Gaia-only prediction (single star, and orbit posterior) at the ground epochs, made before fitting them."""
import numpy as np,sys;from gaia_fit import *
G=gaia_data(raw);rng=np.random.default_rng(1)
def pf(t):
    n=(t-2000)*365.25;L=np.radians(280.46+.9856474*n);g=np.radians(357.528+.9856003*n);lam=L+np.radians(1.915*np.sin(g)+.02*np.sin(2*g));R=1.00014-.01671*np.cos(g);ep=np.radians(23.439);x,y,q=-R*np.cos(lam),-R*np.sin(lam)*np.cos(ep),-R*np.sin(lam)*np.sin(ep);a,d=np.radians(115.385236),np.radians(-25.048775);return x*np.sin(a)-y*np.cos(a),x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-q*np.cos(d)
def pred(z,T):
    r=G.y-signal(z,G);iv=1/(G.sig**2+np.exp(z[:,8])[:,None]**2);H=np.einsum('ni,ij,ik->njk',iv,G.L,G.L);b=np.einsum('ni,ni,ij->nj',iv,r,G.L);C=np.linalg.inv(H);m=np.einsum('njk,nk->nj',C,b)+np.einsum('njk,nk->nj',np.linalg.cholesky(C),rng.normal(size=b.shape))
    pa,pd=pf(T);t=T-2017.5;o,q=np.ones(len(T)),np.zeros(len(T));e=signal(z,Data(t,o,q,pa,0,0,0,0,0))+m[:,[0]]+m[:,[2]]*t;n=signal(z,Data(t,q,o,pd,0,0,0,0,0))+m[:,[1]]+m[:,[3]]*t;return e,n
if __name__=='__main__':
    z=np.load('post_gaia.npz')['s'].reshape(-1,9);z=z[rng.choice(len(z),4000)]
    T=np.array([2010.2,2011.1,2012.21,2012.36,2012.8,2014.05,2017.05,2018.27,2019.0,2022.,2024.31,2026.]);e,n=pred(z,T)
    X=np.column_stack([G.L,G.pf]);b=np.linalg.lstsq(X/G.sig[:,None],G.y/G.sig,rcond=None)[0];pa,pd=pf(T);M=np.exp(z[:,3])
    for i,t in enumerate(T):
        q=lambda x:'%.1f (%.1f %.1f)'%tuple(np.percentile(x[:,i],[50,16,84]));print(t,'single %.1f %.1f'%(b[0]+b[2]*(t-2017.5)+b[4]*pa[i],b[1]+b[3]*(t-2017.5)+b[4]*pd[i]),'orbit E',q(e),'N',q(n),'| M<5: E',q(e[M<5]),'N',q(n[M<5]),'M>20 E',q(e[M>20]),'N',q(n[M>20]))
