import numpy as np,glob,os
TAG=os.environ.get('TAG','')
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
C=299792.458
WP=fits.open('phx/WAVE.fits')[0].data.astype(float); s=(WP>8250)&(WP<9100); wv=WP[s]; q2=1e8/wv**2; wa=wv/(1+5.792105e-2/(238.0185-q2)+1.67917e-3/(57.362-q2)); G=np.arange(8280,9070,.2)
SY={t:gaussian_filter1d(np.interp(G,wa,gaussian_filter1d(fits.open(f'phx/{t}.fits')[0].data[s].astype(float),6)),2.5/2.355/.2) for t in('04500-1.50','05000-2.50','05800-3.50')}
def rv(lam,f,e,t,vg=np.arange(-400,301,20.)):
    m=(lam>8440)&(lam<8940)&np.isfinite(f)&(e>0); x=lam[m];y=f[m];w=1/np.clip(e[m],1e-3,None); med=np.median(y); 
    if med<=0: return np.nan,np.nan,np.nan,np.nan
    B=np.polynomial.chebyshev.chebvander((x-x.mean())/250,3); g=np.ones(len(x),bool)
    for it in range(3):
        X=[];cs=[]
        for v in vg:
            T=np.interp(x/(1+v/C),G,SY[t]); T=T/np.median(T); A=np.c_[B*T[:,None],B[:,:2]]; Aw=(A*w[:,None])[g]; c=np.linalg.solve(Aw.T@Aw+1e-9*np.eye(6),Aw.T@(y*w)[g]); r=(y-A@c)*w; X.append((r[g]**2).sum()); cs.append(r)
        k=int(np.clip(np.argmin(X),1,len(vg)-2)); r=cs[k]; sg=1.48*np.median(np.abs(r[g])); n=np.abs(r)<4*sg
        if (n==g).all(): break
        g=n
    p=np.polyfit(vg[k-1:k+2],X[k-1:k+2],2); return -p[1]/2/p[0],np.sqrt(max(X[k]/g.sum(),1)/p[0]) if p[0]>0 else 99,med,med*np.median(w)
def one(a): return [rv(*x) for x in a]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as PE
    D={f[-13:-4]:np.load(f) for f in sorted(glob.glob(f'muse/ext{TAG}_5*.npz')) if f[-13:-4] not in('58280.176','58316.100','58653.073')}
    DD={t:{k:z[k] for k in z.files} for t,z in D.items()}
    S,I=DD['58192.390']['S'],DD['58192.390']['I']; dd=np.hypot(S[:,0],S[:,1]); j0=list(I).index(62953965)
    cand=[j for j in range(len(I)) if dd[j]<4 and (S[j,2]<18.4)]
    cand=sorted(cand,key=lambda j:S[j,2]); cand=cand[:22]+[j for j in cand[22:] if abs(S[j,2]-S[j0,2])<.5]; cand=list(dict.fromkeys(cand+[j0])); print(len(cand))
    jobs=[]
    for k in cand:
        L=[]
        for t,z in DD.items():
            j=np.where(z['I']==I[k])[0][0]; L.append((z['lam'],z['X'][j].astype(float),z['e'][j].astype(float),'05800-3.50' if k==j0 else '05000-2.50'))
        jobs.append(L)
    with PE(int(os.environ.get("NW","3"))) as ex: V={I[k]:np.array(r) for k,r in zip(cand,ex.map(one,jobs))}
    np.savez(f'muse/all{TAG}.npz',ids=np.array(list(V)),v=np.array([V[i] for i in V]),t=np.array([float(x) for x in D]),S=np.array([S[list(I).index(i)] for i in V]))
    br=[i for i in V if S[list(I).index(i),2]<16.7]; zp=np.nanmedian([V[i][:,0]-np.nanmedian(V[i][:,0]) for i in br],0)
    print('t',list(D)); print('zp',np.round(zp),len(br))
    pub=np.loadtxt('muse/pub.txt'); 
    for i in sorted(V,key=lambda i:S[list(I).index(i),2]):
        a=V[i]; k=list(I).index(i); v=a[:,0]-zp; print(int(i),'R %.1f d %.1f"'%(S[k,2],dd[k]),'med %.0f rrms %.0f sd %.0f'%(np.nanmedian(v),1.48*np.nanmedian(np.abs(v-np.nanmedian(v))),np.nanstd(v)),'e %.0f'%np.nanmedian(a[:,1]), np.round(v).tolist() if k==j0 else '')
    a=V[62953965]; v=a[:,0]-zp; t=np.array([float(x) for x in D]); np.savetxt(f'muse/mine{TAG}.txt',np.c_[t,v,a[:,1],a[:,2],a[:,3]],fmt='%.3f %.1f %.1f %.0f %.1f')
    for x,y,e_ in zip(t,v,a[:,1]):
        q=pub[np.abs(pub[:,0]-x)<.004]; print(x,'mine %.0f+-%.0f'%(y,e_),'pub',q[0,1:3] if len(q) else None)
