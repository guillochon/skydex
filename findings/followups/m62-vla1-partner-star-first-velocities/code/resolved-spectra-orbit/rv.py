import numpy as np, json,sys
from astropy.io import fits
from scipy.signal import find_peaks
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
C=299792.458
V=['ocui%02d010'%i for i in [2,5,6,7,8,9,10,11,12,13]]
S={};T={}
for v in V:
    h=fits.open(f'hst/{v}_sx2.fits'); hd=h[1].header
    w=hd['CRVAL1']+(np.arange(1201)+1-hd['CRPIX1'])*hd['CD1_1']
    S[v]=(h[1].data.astype(float)*1e17,h[2].data.astype(float)*1e17,h[3].data); T[v]=(hd['EXPSTART']+hd['EXPEND'])/2
sel=(w>4500)&(w<5600)
P=np.mean([np.nanmedian(S[v][0][:,sel],axis=1) for v in V],axis=0)
pk,_=find_peaks(P,height=8,prominence=5)
def ext(v,y0,hw=9):
    d,e,q=S[v]; ys=np.arange(y0-hw,y0+hw+1); wl=np.nanmedian(d[y0-hw:y0+hw+1][:,sel],axis=1)
    c=[p for p in pk if abs(p-y0)<=hw-1]; 
    if y0 not in c: c=[y0]+c
    c=[y0]+[p for p in c if p!=y0]
    def mod(p): return p[0]+sum(p[3+i]*np.exp(-0.5*((ys-cc-p[1])/p[2])**2) for i,cc in enumerate(c))
    r=least_squares(lambda p:mod(p)-wl,[max(0,wl.min()),0,1.0]+[max(wl[cc-y0+hw],1) for cc in c],bounds=([-50,-1.5,.6]+[0]*len(c),[1e4,1.5,1.8]+[1e6]*len(c)),loss='soft_l1',f_scale=5)
    p=r.x; A=np.array([np.ones(len(ys))]+[np.exp(-0.5*((ys-cc-p[1])/p[2])**2) for cc in c]).T
    D=d[y0-hw:y0+hw+1]; E=e[y0-hw:y0+hw+1]; 
    f=np.zeros(1201);fe=np.zeros(1201)
    for j in range(1201):
        ok=np.isfinite(D[:,j])&(E[:,j]>0)
        sg=np.sqrt(E[:,j]**2+(0.03*np.abs(D[:,j]))**2)
        x=None
        for it in range(3):
            if ok.sum()<A.shape[1]+2: break
            W=1/sg[ok]**2; M=(A[ok].T*W)@A[ok]+1e-12*np.eye(A.shape[1]); x=np.linalg.solve(M,(A[ok].T*W)@D[ok,j]); 
            bad=ok&(np.abs(D[:,j]-A@x)>5*sg)
            if not bad.any(): break
            ok&=~bad
        if x is None: f[j]=np.nan;fe[j]=1e9;continue
        f[j]=x[1]; fe[j]=np.sqrt(np.linalg.inv(M)[1,1])
    b=~np.isfinite(f); f[b]=np.interp(w[b],w[~b],f[~b])
    return f,fe,p
masks=[(4320,4362),(4840,4882),(4085,4118),(3880,3900),(3950,3990)]
lo,hi=4000,5650
u=np.arange(np.log(lo),np.log(hi),1.0e-4*2.5)   # 75 km/s
use=np.ones(len(u),bool)
for a,b in masks: use&=~((np.exp(u)>a)&(np.exp(u)<b))
def cont(x,f,deg=9):
    z=(x-x.mean())/np.ptp(x)*2; ok=np.isfinite(f)
    for _ in range(6):
        c=np.polynomial.chebyshev.chebfit(z[ok],f[ok],deg); r=f-np.polynomial.chebyshev.chebval(z,c); s=1.48*np.median(np.abs(r[ok])); ok=(r>-1.5*s)&(r<4*s)
    return np.polynomial.chebyshev.chebval(z,c)
def norm(f,fe):
    m=(w>lo-60)&(w<hi+60); c=cont(w[m],f[m]); return w[m],f[m]/c,np.clip(fe[m]/c,.003,None)
def fit(wn,fn,en,tem,mask=None,vr=np.arange(-400,401,10.)):
    # tem: spline in ln lam. fit shift + quadratic continuum
    m=(wn>lo+15)&(wn<hi-15)
    for a,b in masks: m&=~((wn>a)&(wn<b))
    if mask is not None: m&=mask(wn)
    x=np.log(wn[m]); z=(x-x.mean())*5; y=fn[m]; s=en[m].copy()
    def chi(v,s,ret=0):
        t=tem(x-v/C); A=np.stack([t,t*z,t*z*z,np.ones_like(t)],1)/s[:,None]; b=y/s; c=np.linalg.lstsq(A,b,rcond=None)[0]; r=b-A@c
        return r if ret else np.sum(r**2)
    for it in range(3):
        X=np.array([chi(v,s) for v in vr]); k=int(np.clip(np.argmin(X),1,len(vr)-2))
        a=np.polyfit(vr[k-1:k+2],X[k-1:k+2],2); v0=-a[1]/2/a[0]
        r=chi(v0,s,1); 
        bad=np.abs(r)>5*1.48*np.median(np.abs(r)); s[bad]=1e6
    a=np.polyfit(vr[k-1:k+2],[chi(v,s) for v in vr[k-1:k+2]],2); v0=-a[1]/2/a[0]; r=chi(v0,s,1); n=(s<1e5).sum()
    return v0,np.sqrt(1/a[0])*np.sqrt(max(1,np.sum(r**2)/(n-5))),np.sum(r**2)/(n-5)
def tmpl(specs,vs):
    Y=[];W=[]
    for (wn,fn,en),v in zip(specs,vs):
        g=CubicSpline(np.log(wn),fn)(u+v/C); Y.append(g); W.append(np.full(len(u),1/np.median(en)**2))
    Y=np.array(Y);W=np.array(W); md=np.median(Y,0); W=W*(np.abs(Y-md)<0.08); return CubicSpline(u,(Y*W).sum(0)/np.maximum(W.sum(0),1e-9),extrapolate=True)
def rel(y0,verbose=0):
    X=[ext(v,y0) for v in V]; sp=[norm(f,e) for f,e,p in X]
    fl=[np.median(f[sel]) for f,e,p in X]; snr=[np.median(f[sel]/e[sel]) for f,e,p in X]
    vs=np.zeros(len(V))
    for it in range(5):
        r=[]
        for i in range(len(V)):
            t=tmpl([s for j,s in enumerate(sp) if j!=i],[q for j,q in enumerate(vs) if j!=i]); r.append(fit(*sp[i],t))
        r=np.array(r); new=r[:,0]; new=new-np.average(new); 
        if np.max(np.abs(new-vs))<.5: vs=new;break
        vs=0.5*vs+0.5*new if it>1 else new
    return dict(row=int(y0),v=vs,e=r[:,1],c2=r[:,2],flux=np.array(fl),snr=np.array(snr),dy=[p[1] for _,_,p in X],sp=sp)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as PE
    o=sorted(pk,key=lambda y:-P[y]); o=[int(y) for y in o if 30<y<1170][:36]
    if 984 not in o:o.append(984)
    print(len(pk))
    with PE(3) as ex: R=list(ex.map(rel,o))
    import pickle; pickle.dump((V,T,R),open('hst/rv.pkl','wb'))
    print('MJD',[round(T[v],2) for v in V])
    for r in R: print(r['row'],'flux %.0f'%np.mean(r['flux']),'snr %.0f'%np.mean(r['snr']),np.round(r['v']).astype(int),'e',np.round(np.median(r['e']),1),'sd %.1f'%np.std(r['v'],ddof=1),'c2 %.2f'%np.median(r['c2']))
