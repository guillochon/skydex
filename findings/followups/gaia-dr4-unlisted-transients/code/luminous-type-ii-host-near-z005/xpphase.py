# phase-constrained: template age (since discovery/explosion) must match the object's allowed age; plus calibrated null for improvement over smooth
import numpy as np,sys;sys.path.insert(0,'s')
import re
src=open('s/xpjoint.py').read().split("t1=time.time()")[0];exec(src)
NS=200;rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 5)
def run(phase):
    J=np.full((len(gs),len(cls),len(zs),NS+1),1e6);base=np.zeros(NS+1)
    for ie,G in enumerate(gs):
        Y,E,R,B=stack([o for o in O if round(o[0])==G]);b=min((lin(Y,E,R,B,bbf(t),2)[0],t) for t in(4000,5000,6000,8000,10000,15000))
        c2,c,A=lin(Y,E,R,B,bbf(b[1]),2);sc=max(1,np.sqrt(c2/(len(Y)-A.shape[1])));sm=A@c
        D=np.c_[Y/E,(sm/E)[:,None]+rng.normal(size=(len(Y),NS))*sc]/sc
        Bq=np.linalg.qr(B/E[:,None])[0];D-=Bq@(Bq.T@D);D2=(D**2).sum(0);Rw=R/E[:,None];Rw=Rw-Bq@(Bq.T@Rw)
        bb=np.full(NS+1,1e9)
        for t_ in(4000,5000,6000,8000,10000,15000):
            f=bbf(t_);q=np.linalg.qr(Rw@np.array([f,f*u,f*u*u]).T)[0];bb=np.minimum(bb,D2-((q.T@D)**2).sum(0))
        base+=bb;day=G-2160.8
        for t in TT:
            h=t[5];k=np.where(np.isfinite(h))[0]
            if gr[k[-1]]<760 or gr[k[0]]>430:continue
            if phase and not(day*.93-12<=t[3]<=(day+38)*.97+12):continue
            h2=h.copy();h2[:k[0]]=np.nanmedian(h[k[0]:k[0]+20]);h2[k[-1]+1:]=np.nanmedian(h[k[-1]-20:k[-1]]);ic=cls.index(C[t[0]])
            for iz,z in enumerate(zs):
                f=np.interp(cen/(1+z),gr,h2);q=np.linalg.qr(Rw@np.array([f,f*u,f*u*u]).T)[0];J[ie,ic,iz]=np.minimum(J[ie,ic,iz],D2-((q.T@D)**2).sum(0))
    return J.sum(0),base
for ph in(False,True):
    J,base=run(ph);g=J.min(0);i17=abs(zs-.172).argmin();imp=base-g.min(0);d17=np.minimum(g[i17],g[i17-1])-g.min(0)
    print('phase-constrained' if ph else 'free',': improvement over smooth data',imp[0].round(1),'null median/95/max',np.percentile(imp[1:],[50,95,100]).round(1),'p=',(imp[1:]>=imp[0]).mean(),'| dchi2(.17) data',d17[0].round(1),'null',np.percentile(d17[1:],[50,95,100]).round(1),'p=',(d17[1:]>=d17[0]).mean())
    for i,c in enumerate(cls):
        q=J[i,:,0]
        if q.min()<1e5:print('   ',c,'z',zs[q.argmin()],round(q.min(),1),' at .172',round(min(q[i17],q[i17-1]),1),'  smooth',round(base[0],1))
    G0=g[:,0];print('   z 1-sigma-ish (dchi2<4):',zs[G0<G0.min()+4],' (dchi2<9):',zs[G0<G0.min()+9])
