"""Gaia-only predictions at the ground epochs, as offsets from a straight line through the Gaia single-star fit. Written before the images were measured."""
import numpy as np,sys;from gaia_fit import *
G=gaia_data(raw);rng=np.random.default_rng(1)
def pf(t,ra=223.523783,de=32.578277):
    n=(t-2000)*365.25;L=np.radians(280.46+.9856474*n);g=np.radians(357.528+.9856003*n);lam=L+np.radians(1.915*np.sin(g)+.02*np.sin(2*g));R=1.00014-.01671*np.cos(g);ep=np.radians(23.439);x,y,q=-R*np.cos(lam),-R*np.sin(lam)*np.cos(ep),-R*np.sin(lam)*np.sin(ep);a,d=np.radians(ra),np.radians(de);return x*np.sin(a)-y*np.cos(a),x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-q*np.cos(d)
def draws(n=4000,f='post_gaia1.npz'):
    z=np.load(f)['s'].reshape(-1,9);return z[rng.choice(len(z),n)]
def pred(z,T,G=G):
    r=G.y-signal(z,G);iv=1/(G.sig**2+np.exp(z[:,8])[:,None]**2);H=np.einsum('ni,ij,ik->njk',iv,G.L,G.L);b=np.einsum('ni,ni,ij->nj',iv,r,G.L);C=np.linalg.inv(H);m=np.einsum('njk,nk->nj',C,b)+np.einsum('njk,nk->nj',np.linalg.cholesky(C),rng.normal(size=b.shape))
    pa,pd=pf(T);t=T-2017.5;o,q=np.ones(len(T)),np.zeros(len(T));e=signal(z,Data(t,o,q,pa,0,0,0,0,0))+m[:,[0]]+m[:,[2]]*t;n=signal(z,Data(t,q,o,pd,0,0,0,0,0))+m[:,[1]]+m[:,[3]]*t;return e,n
def single(T,G=G):
    X=np.column_stack([G.L,G.pf]);b=np.linalg.lstsq(X/G.sig[:,None],G.y/G.sig,rcond=None)[0];pa,pd=pf(T);return b[0]+b[2]*(T-2017.5)+b[4]*pa,b[1]+b[3]*(T-2017.5)+b[4]*pd,b
if __name__=='__main__':
    T=np.array([2003.32,2011.,2016.152,2016.265,2016.42,2017.1,2017.26,2017.38,2018.13,2019.17,2021.3728,2022.5622,2024.,2026.726]);z=draws();e,n=pred(z,T);se,sn,b=single(T);M=np.exp(z[:,3]);print('single fit',b)
    for i,t in enumerate(T):
        q=lambda x:'%.1f (%.1f %.1f)'%tuple(np.percentile(x[:,i],[50,16,84]));print(t,'single %.1f %.1f'%(se[i],sn[i]),'orbit E',q(e),'N',q(n),'| M<2.5 E',q(e[M<2.5]),'N',q(n[M<2.5]),'| M>5 E',q(e[M>5]),'N',q(n[M>5]))
