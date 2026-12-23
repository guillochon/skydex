"""TESS limits. Bad times removed: within 1 d of an orbit/gap edge, or background above 1.5x the sector median, or background changing fast. Dips searched with 1,2,4 h boxes; injections at random clean times."""
import glob,numpy as np,json,os
FL=dict(B=6.6,A=3.05,C=2.47);R={}
def clean(z):
    t,h,B=z["t"],z["h"],z["B"];dt=np.median(np.diff(t));e=np.r_[t[0],np.ravel([[t[i],t[i+1]] for i in np.where(np.diff(t)>.3)[0]]),t[-1]]
    g=np.min(abs(t[:,None]-e[None]),1)>1.0;g&=B<1.5*np.median(B);n=max(1,int(.08/dt));db=np.abs(np.r_[np.full(n,0),B[2*n:]-B[:-2*n],np.full(n,0)]);g&=db<.12*np.median(B)
    s=1.4826*np.median(abs(h[g]-np.median(h[g])));g&=h<6*s;return t[g],h[g]-np.median(h[g]),dt
def box(t,h,dt,hrs):
    n=max(2,int(round(hrs/24/dt)));c=np.cumsum(np.r_[0,h]);m=(c[n:]-c[:-n])/n;ok=(t[n-1:]-t[:len(t)-n+1])<hrs/24*1.25;return ((t[n-1:]+t[:len(t)-n+1])/2)[ok],m[ok]
for k in "BAC":
    Z={}
    for p in sorted(glob.glob(f"tess/{k}_*.npz")):
        z=np.load(p)
        if z["h"].std()>.05: Z[p[-8:-4]]=clean(z)
    F=FL[k];r=dict(days=round(sum(len(t)*dt for t,h,dt in Z.values()),1),sectors=list(Z));
    for hrs in (1,2,4):
        lo,hi,sd=[],[],[]
        for s,(t,h,dt) in Z.items():
            tt,m=box(t,h,dt,hrs);q=1.4826*np.median(abs(m-np.median(m)));sd.append(q/F);lo.append((m.min()/F,s,tt[m.argmin()]));hi.append(m.max()/F)
        thr=max(max(hi),0);rng=np.random.default_rng(1);rec={}
        for dep in (.2,.3,.4,.5,.6,.8):
            hit=0;N=400
            for _ in range(N):
                s=list(Z)[rng.integers(len(Z))];t,h,dt=Z[s];i=rng.integers(len(t));w=abs(t-t[i])<hrs/48;x=h-dep*F*w;a=max(0,i-int(.5/dt));b=i+int(.5/dt);tt,m=box(t[a:b],x[a:b],dt,hrs);hit+=(len(m)>0 and m.min()/F<-thr)
            rec[dep]=hit/N
        r[f"{hrs}h"]=dict(sd=round(float(np.median(sd)),3),deepest=[round(float(min(lo)[0]),3),min(lo)[1],round(float(min(lo)[2]),2)],highest=round(float(max(hi)),3),recovered=rec)
    R[k]=r;print(k,json.dumps(r))
json.dump(R,open("tess_limits.json","w"),indent=1)
