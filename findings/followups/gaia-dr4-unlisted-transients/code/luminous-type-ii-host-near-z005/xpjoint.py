import numpy as np,sys,time,psutil;sys.path.insert(0,'s')
from xpfit import *
try:psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:pass
CL={'II':'SN1999em SN2004et SN2005cs SN2007od SN2012aw SN2013ab SN2013by SN2013ej SN2013fs SN2014G SN2017eaw SN2009kr'.split(),
'IIn':'SN1998S SN1999el SN2005ip SN2007pk SN2008fq SN2009ip SN2009kn SN2010jl SN2011ht SN2006gy SN2005gj'.split(),
'SLSN-II':'SN2008es SN2008am CSS121015_004244+132827 SN2013hx'.split(),
'SLSN-I':'LSQ12dlf PTF10aagc PTF12dam SN2010gx SN2011ke SN2012il SN2015bn SN2017egm SN2018bsz iPTF13ehe'.split(),
'other':'SN1998bw SN2011fe SN2012fr SN2013bb SN2013df'.split()}
C={n:c for c in CL for n in CL[c]}
O=rows('gdl/EPOCH_SPECTRUM_XP.votable');gs=np.unique(np.round([o[0] for o in O]))
zs=np.round(np.r_[np.arange(.0,.13,.006),np.arange(.13,.24,.012)],4)
T=np.load('tplx.npy',allow_pickle=True)
# thin: at most one spectrum per 6-day phase bin per SN (keeps the first)
seen=set();TT=[]
for t in T:
    k=(t[0],int(t[3]//6) if t[3]<200 else int(t[3]//40)+1000)
    if t[0] in C and k not in seen:seen.add(k);TT.append(t)
print(len(TT),'templates');rng=np.random.default_rng(5);NS=150
cls=list(CL);tot={};allm=np.full((len(gs),len(cls),len(zs),NS+1),np.inf)
t1=time.time()
for ie,G in enumerate(gs):
    Y,E,R,B=stack([o for o in O if round(o[0])==G]);b=min((lin(Y,E,R,B,bbf(t),2)[0],t) for t in(4000,5000,6000,8000,10000,15000))
    c2,c,A=lin(Y,E,R,B,bbf(b[1]),2);sc=max(1,np.sqrt(c2/(len(Y)-A.shape[1])));sm=A@c
    D=np.c_[Y/E,(sm/E)[:,None]+rng.normal(size=(len(Y),NS))*sc]/sc;D2=(D**2).sum(0)
    Bq=np.linalg.qr(B/E[:,None])[0];D-=Bq@(Bq.T@D);D2=(D**2).sum(0)
    AA=np.linalg.qr(np.c_[np.array([R@(bbf(b[1])*u**j) for j in range(3)]).T/E[:,None]-0])[0]
    base=lin(Y,E,R,B,bbf(b[1]),2)[0]/sc**2;tot.setdefault('base',[]).append(base);tot.setdefault('sc',[]).append(sc)
    Rw=R/E[:,None];Rw=Rw-Bq@(Bq.T@Rw)
    for t in TT:
        h=t[5];k=np.where(np.isfinite(h))[0]
        if gr[k[-1]]<760 or gr[k[0]]>430:continue
        h2=h.copy();h2[:k[0]]=np.nanmedian(h[k[0]:k[0]+20]);h2[k[-1]+1:]=np.nanmedian(h[k[-1]-20:k[-1]]);ic=cls.index(C[t[0]])
        for iz,z in enumerate(zs):
            f=np.interp(cen/(1+z),gr,h2);M=Rw@np.array([f,f*u,f*u*u]).T;q=np.linalg.qr(M)[0];x=D2-((q.T@D)**2).sum(0)
            allm[ie,ic,iz]=np.minimum(allm[ie,ic,iz],x)
print('time',round(time.time()-t1),'noise scale',np.round(tot['sc'],2),'smooth base chi2',np.round(tot['base'],1),sum(tot['base']).round(1))
J=allm.sum(0) # class x z x sims
for i,c in enumerate(cls):
    q=J[i,:,0];print(c,'best z',zs[q.argmin()],'chi2',q.min().round(1),'| z=.036',q[6].round(1),'.048',q[8].round(1),'.072',q[12].round(1),'.09',q[15].round(1),'.166',q[abs(zs-.166).argmin()].round(1),'.178',q[abs(zs-.178).argmin()].round(1))
g=J.min(0);print('any class: chi2(z)',dict(zip(zs,g[:,0].round(1))))
im=sum(tot['base'])-g[:,0].min();print('improvement over smooth',round(im,1))
# null: improvement in simulations of smooth spectra (recompute their own smooth chi2 ~ N-params)
null=[]
np.savez('xpjoint.npz',J=J,zs=zs,cls=cls,base=tot['base'],allm=allm)
s=g[:,1:].min(0);rel=np.array([J[:,abs(zs-.172).argmin()-0,k].min()-J[:,:,k].min() for k in range(NS+1)])
print('null best chi2: median',np.median(s).round(1),'5%',np.percentile(s,5).round(1),'min',s.min().round(1),' data',g[:,0].min().round(1),'frac null<=data',(s<=g[:,0].min()).mean())
print('dchi2 z=.172 vs best: data',rel[0].round(1),'null 50/95/max',np.percentile(rel[1:],[50,95,100]).round(1))
