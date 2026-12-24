import numpy as np,pandas as pd,os
wl=np.arange(380,921,4.)
c=pd.read_csv('ctl.csv',dtype={'GaiaEDR3':str});c=c[[os.path.exists(f'ctl/{s}.npy') for s in c.GaiaEDR3]].reset_index(drop=True)
S=np.array([np.load(f'ctl/{s}.npy') for s in c.GaiaEDR3]);A=np.load('raw/A_MEAN_SPECTRUM_XP.npy')
def idx(a,l,h,b):
    f=a[0]*wl**2;m=(wl>=l)&(wl<=h);k=np.zeros(len(wl),bool)
    for p,q in b:k|=(wl>=p)&(wl<=q)
    co=np.polyfit(wl[k]-600,np.log(np.maximum(f[k],f.max()*1e-3)),2 if len(b)>2 else 1);return 100*(1-np.mean(f[m]/np.exp(np.polyval(co,wl[m]-600))))
I=dict(Ha=(640,672,[(590,630),(684,730)]),Hb=(474,498,[(448,466),(510,540)]),Swan=(455,520,[(405,435),(550,600)]),Hg=(425,442,[(405,417),(450,468)]))
T=pd.DataFrame({k:[idx(a,*v) for a in S] for k,v in I.items()});T['cls']=c.specClass;T['G']=c.Gmag;T['T']=c.TeffH.astype(float)
for k in T.cls.unique():
    t=T[T.cls==k];print(k,len(t),{q:'%.1f+-%.1f'%(t[q].median(),1.48*np.median(abs(t[q]-t[q].median()))) for q in I})
print('A',{k:round(idx(A,*v),2) for k,v in I.items()});B=np.load('raw/B_MEAN_SPECTRUM_XP.npy');print('B',{k:round(idx(B,*v),2) for k,v in I.items()})
r=np.random.default_rng(0);print('A noise',{k:round(np.std([idx(np.array([A[0]+A[1]*r.normal(size=len(wl)),A[1]]),*v) for _ in range(200)]),2) for k,v in I.items()})
T.to_csv('typ.csv',index=False)
