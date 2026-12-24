"""Which repeat periods agree with every epoch, and how often would a random on/off history look as periodic?
State: faint if fainter-threshold > max(err,0.15); bright if threshold-fainter > max(err,0.15); otherwise unused.
A period is allowed if, folded, the faint epochs sit in one unbroken stretch of phase (<=2 changes round the circle)."""
import os;os.chdir(os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,sys
TH=float(sys.argv[1]) if len(sys.argv)>1 else .6;MC=len(sys.argv)<3
T=pd.read_csv("epochs.csv")
# plate series from the same season are averaged (inverse variance, error never below 0.12)
old=T.source.str.startswith("DASCH");R=[]
for y,q in T[old].groupby(T.yr.astype(int)):
    w=1/q.err**2;R.append(dict(source="DASCH",yr=np.average(q.yr,weights=w),fainter=np.average(q.fainter,weights=w),err=max(.12,w.sum()**-.5,(np.average((q.fainter-np.average(q.fainter,weights=w))**2,weights=w)/max(len(q)-1,1))**.5)))
T=pd.concat([pd.DataFrame(R),T[~old]]).sort_values("yr").reset_index(drop=True);T.to_csv("seasons.csv",index=False)
m=np.maximum(T.err,.15);s=np.where(T.fainter-TH>m,1,np.where(TH-T.fainter>m,0,-1))
t=T.yr.values[s>=0];s=s[s>=0];o=np.argsort(t);t=t[o];s=s[o]
def allowed(t,s,P):
    ph=np.argsort((t[None]/P[:,None])%1,axis=1);q=s[ph];return (q!=np.roll(q,1,1)).sum(1)<=2
def rngs(P,a):
    out=[];i=0
    while i<len(P):
        if a[i]:
            j=i
            while j+1<len(P) and a[j+1]: j+=1
            out.append((round(P[i],2),round(P[j],2)));i=j
        i+=1
    return out
P=np.arange(5,60,.02)
print("used",len(t),"faint",s.sum());print("runs",[(round(t[i],1),int(s[i])) for i in range(len(t)) if i==0 or s[i]!=s[i-1]])
a=allowed(t,s,P);print("allowed, all epochs",rngs(P,a))
t2=np.r_[t,2025.5,2026.6];s2=np.r_[s,1,1];a2=allowed(t2,s2,P);print("allowed, all epochs, 2025-26 forced to count as faint",rngs(P,a2))
old=t>1920;print("without the 1896 plate",rngs(P,allowed(t[old],s[old],P)))
if not MC: sys.exit()
# Monte Carlo
rng=np.random.default_rng(5);Pm=np.arange(15,40,.05);nt=(np.diff(s)!=0).sum();print("observed changes",nt)
for name,shape in(("random (exponential) lengths",1),("fairly regular lengths (30% scatter)",11)):
  for tt,ss,lab in((t,s,"all epochs"),(t2,s2,"2025-26 forced faint")):
    hit=n=wid=0;W=allowed(tt,ss,Pm).sum();k0=(np.diff(ss)!=0).sum()
    while n<2500:
        d=rng.gamma(shape,11.2/shape,60);e=1896-rng.uniform(0,40)+np.cumsum(d);z=(np.searchsorted(e,tt)+rng.integers(2))%2
        if (np.diff(z)!=0).sum()<k0: continue
        n+=1;c=allowed(tt,z,Pm).sum();hit+=c>0;wid+=c>=W
    print(name,lab,"chance of any allowed period 15-40 yr:",hit/n,"at least as wide",wid/n)
