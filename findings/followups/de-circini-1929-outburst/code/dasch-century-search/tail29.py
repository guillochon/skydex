"""Forced photometry of the 1929 tail at the fixed position of P, with quiet-year plates and blank positions as controls."""
import numpy as np,json,glob,search as S
from astropy.io import fits
from scipy.ndimage import map_coordinates
from multiprocessing import Pool
R=[r for r in map(json.loads,open('all.jsonl')) if r['status']=='ok' and r['m90']>15.3 and ('_mf' in r['file'] or '_rb' in r['file']) and not r.get('rescue')]
B=S.B; N=835
def one(r):
    z=fits.getdata(f"sess/cutouts/{r['file']}.fits").astype(float); w=(np.isfinite(z)&(z!=0)).astype(float); z=np.where(w>0,z,0); z=np.where(w>0,z-np.median(z[w>0]),0)
    yr=2000+(r['mjd']-51544.5)/365.25; X,Y=S.proj(S.ra+S.pra*(yr-2016)/3.6e6/np.cos(np.radians(S.DE0)),S.de+S.pde*(yr-2016)/3.6e6); C=S.controls(*S.proj(S.ra+S.pra*-86/3.6e6/np.cos(np.radians(S.DE0)),S.de+S.pde*-86/3.6e6))
    # affine registration from stars, re-derived with centroids
    D=S.dog(z,w,2.2); dx,dy=r['tx']-417,r['ty']-417
    k=np.where((B<15.5)&(X>20)&(X<N-20)&(Y>20)&(Y<N-20))[0]; p=[]
    for i in k:
        x,y=int(round(X[i]+dx)),int(round(Y[i]+dy))
        if not(8<x<N-8 and 8<y<N-8): continue
        c=D[y-5:y+6,x-5:x+6]; m=np.clip(c-c.max()*.5,0,None); yy,xx=np.mgrid[-5:6,-5:6]; p.append((X[i],Y[i],x+(m*xx).sum()/m.sum(),y+(m*yy).sum()/m.sum()))
    p=np.array(p); G=np.c_[np.ones(len(p)),(p[:,:2]-417)/400]; ww=np.ones(len(p))
    for _ in range(12): c=np.linalg.lstsq(G*ww[:,None],p[:,2:]*ww[:,None],rcond=None)[0]; e=p[:,2:]-G@c; ww=1/(1+(np.hypot(*e.T)/.7)**2)
    ap=lambda x,y:np.c_[np.ones(np.size(x)),(np.ravel(x)-417)/400,(np.ravel(y)-417)/400]@c
    at=lambda q:map_coordinates(D,[q[:,1],q[:,0]],order=1,mode='nearest')
    from scipy.spatial import cKDTree
    s=np.where((B>14.6)&(B<17.2)&(X>25)&(X<N-25)&(Y>25)&(Y<N-25))[0]; b=np.where(B<18.5)[0]; t=cKDTree(np.c_[X[b],Y[b]])
    s=np.array([i for i in s if all(b[j]==i or B[b[j]]>B[i]+1.5 for j in t.query_ball_point((X[i],Y[i]),22/1.44))])
    v=at(ap(X[s],Y[s])); f=10**(-.4*(B[s]-16)); vc=at(ap(C[:,0],C[:,1])); z0=np.median(vc)
    use=f<2.6; a=np.sum((v[use]-z0)*f[use])/np.sum(f[use]**2)   # density per unit flux (B=16 -> 1), near-linear regime
    P=at(ap(*S.proj(229.469500,-61.954508)))[0]
    return dict(file=r['file'][6:].split('m')[0] if r['file'][6]!='m' else 'mf'+r['file'][8:13],full=r['file'],mjd=r['mjd'],F=(P-z0)/a,C=((vc-z0)/a).tolist(),sat=float(((v[~use]-z0)/a).mean() if (~use).any() else 0),n=len(s))
if __name__=='__main__':
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    with Pool(3) as p: Q=p.map(one,R,chunksize=2)
    Q.sort(key=lambda q:q['mjd']); T=np.array([q['mjd'] for q in Q]); F=np.array([q['F'] for q in Q]); C=np.array([q['C'] for q in Q]); json.dump([{k:v for k,v in q.items() if k!='C'} for q in Q],open('tail29.json','w'))
    day=T-25689.022; sig=1.4826*np.median(abs(C-np.median(C,1)[:,None]),1)
    print(len(Q),'plates; per-plate blank scatter (flux units, B=16 =1)',np.median(sig).round(3))
    bins=[(-3000,-10),(20,35),(50,65),(65,80),(80,110),(110,150),(150,400),(400,800),(800,6000)]; out=[]
    quiet=(day<-10); 
    for lo,hi in bins:
        k=(day>=lo)&(day<hi)
        if not k.any(): print(lo,hi,'none'); continue
        w=1/sig[k]**2; f=(F[k]*w).sum()/w.sum(); cc=(C[k]*w[:,None]).sum(0)/w.sum(); qc=(C[quiet]/sig[quiet,None]**2).sum(0)/(1/sig[quiet]**2).sum()
        q=(F[quiet]/sig[quiet]**2).sum()/(1/sig[quiet]**2).sum(); ex=f-q; ce=cc-qc; sc=1.4826*np.median(abs(ce-np.median(ce))); s=(ex-np.median(ce))/sc
        o=dict(lo=lo,hi=hi,n=int(k.sum()),mean_day=float(day[k].mean()),flux=float(f),excess=float(ex-np.median(ce)),scatter=float(sc),snr=float(s),B=float(16-2.5*np.log10(ex-np.median(ce))) if ex>np.median(ce) else None,ctrl_ge=int((ce>=ex).sum()),nctrl=C.shape[1]); out.append(o); print({a:(round(b,2) if isinstance(b,float) else b) for a,b in o.items()})
    json.dump(out,open('tail29_bins.json','w'),indent=1)
    k=(day>40)&(day<130); [print(q['file'],round(d,1),round(q['F'],2),round(s,2)) for q,d,s in zip(np.array(Q)[k],day[k],sig[k])]
