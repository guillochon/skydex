"""Injection of 1929- and 2003-shaped eruptions into the real plate record, using real star images on each plate as the injected signal."""
import json,sys,numpy as np
import analyse as A
FA,FB=float(sys.argv[2]),float(sys.argv[3])
T,ok=A.T,A.ok; n=len(T); rng=np.random.default_rng(1929)
SB=[np.array(sorted(r['stars'])) for r in ok]
# B(t), t = days since template zero. 1929: observed points only (no brighter, unseen maximum assumed). 2003: V + 0.39 (Liller's B-V on Oct 11).
TEM={'1929':([0,15.97,18.91,27.9],[10.3,13.7,14.2,14.6]),
     '2003':([0.98,1.99,3.0,8.99,12.99,16.51,161.2],[10.24,10.66,10.99,12.99,13.71,13.99,18.27])}
def mag(k,t):
    a,b=TEM[k]; return np.where((t<a[0])|(t>a[-1]),99,np.interp(t,a,b))
def draw(i,B):
    s=SB[i]
    if B>s[-1,0]+.3: return 0.
    j=np.argsort(abs(s[:,0]-B))[:5]; return s[rng.choice(j),1]/A.thr[i]
def inject(k,t0,dim=0.):
    a=np.searchsorted(T,t0); b=np.searchsorted(T,t0+TEM[k][0][-1]+.01); x=[];t=[]
    for i in range(a,b):
        m=float(mag(k,T[i]-t0))+dim
        if m<16.6: q=draw(i,m)
        else: q=0
        if q>FA: x.append(q); t.append(T[i])
    if not x: return False
    return max(x)>FB or (len(t)>=2 and np.min(np.diff(t))<=A.WIN)
y0,y1=1889.5,1989.75; mj=lambda y:51544.5+(y-2000)*365.25; out={}
for k in TEM:
    for dim in (0.,1.):
        N=12000 if dim==0 else 4000; ys=np.sort(rng.uniform(y0,y1,N)); d=np.array([inject(k,mj(y),dim) for y in ys]); e=d.mean(); out[f'{k}_{dim}']=dict(eff=float(e),err=float((e*(1-e)/N)**.5),n=N,span=y1-y0,eff_years=float(e*(y1-y0)))
        if dim==0:
            out[k+'_by5']=[(int(q),float(d[(ys>=q)&(ys<q+5)].mean())) for q in range(1890,1990,5)]; TEM_d=(ys,d); globals()['D'+k]=TEM_d
        # one eruption (1929) seen in the record: Poisson limits. none beyond it: interval bound conditional on 1929
        E=e*(y1-y0); out[f'{k}_{dim}'].update(rate95_N1=4.744/E,mean_interval_min95=E/4.744,rate95_N0=2.996/E,mean_interval_min95_no_other=E/2.996)
    print(k,out[f'{k}_0.0']); print(' 1 mag fainter',out[f'{k}_1.0']['eff']); print(' by 5 yr',[(a,round(b,2)) for a,b in out[k+'_by5']])
base,span=1929.21,2003.77-1929.21
def eff(k,yc,s):
    ys,d=globals()['D'+k]; w=np.exp(-(ys-yc)**2/2/s**2); inside=(y0-3*s<yc<y1+3*s)
    return float((w*d).sum()/len(ys)*(y1-y0)/np.sqrt(2*np.pi)/s)  # dates outside the record contribute zero efficiency
res=[]
for m in range(1,11):
    P=span/m; row=dict(n=m,interval=P)
    for k in TEM:
        q=1.; L=[]
        for j in range(-60,60):
            yc=base+j*P
            if j in(0,m) or yc>2003.5 or yc<1880: continue
            s=max(.1*P*np.sqrt(min(abs(j),abs(m-j)) if 0<j<m else abs(j)),.3); e=min(eff(k,yc,s),1); q*=1-e; L.append((round(yc,1),round(e,2)))
        row['pmiss_'+k]=q; row['dates_'+k]=L
    res.append(row); print(m,round(P,1),'P(all missed) 1929-like',round(row['pmiss_1929'],4),'2003-like',round(row['pmiss_2003'],4),row['dates_2003'][:9])
out['subdivision']=res; out['rule']=dict(FA=FA,FB=FB,window_d=A.WIN); json.dump(out,open('recur.json','w'),indent=1)
