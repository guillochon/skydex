"""Box dips injected into star single exposures before the zero level is set; same search. Recovered = a window overlapping the dip falls below the threshold (0.1 sigma below the deepest window seen in the star itself, its comparison stars or its blank positions). -> atlas_injections.csv. usage: atlas_inject.py A"""
import json,sys,numpy as np,pandas as pd
from multiprocessing import Pool
import atlas_analyze as Z
def zfast(M,x,e,nf,gi,night,ng):
    rel=np.empty(len(x));er=np.empty(len(x))
    for g in range(ng):
        i=gi==g;a,b=x[i],e[i];k=np.ones(len(a),bool)
        for _ in range(5): w=1/b[k]**2;m=(a[k]*w).sum()/w.sum();r=(a-m)/b;s=max(1,1.4826*np.median(abs(r[k])));k=abs(r)<4*s
        rel[i]=(a-m);er[i]=b*s
    rel/=nf;er/=nf;ok=abs(rel)<5*er+.8;w=1/er[ok]**2;n=night[ok];L=night.max()+1;W=np.bincount(n,w,L);c=np.bincount(n,minlength=L);q=c>0
    t=np.bincount(n,M[ok],L)[q]/c[q];y=np.bincount(n,w*rel[ok],L)[q]/W[q];se=np.sqrt(1/W[q]+.0009);o=np.argsort(t);return t[o],y[o],se[o]
def trial(a):
    k,dep,dur,thr,seed=a;d,_=Z.load(k+"_star");M=d.MJD.values;x=d.uJy.values.copy();e=d.duJy.values;nf=d.nf.values;gi=d.groupby(["F","site"]).ngroup().values;night=pd.factorize(pd.Series(np.floor(M).astype(int).astype(str))+d.site.values)[0]
    r=np.random.default_rng(seed);hit=0;seen=0;hs=0;NT=150
    for _ in range(NT):
        s=r.uniform(M.min(),M.max()-dur);m=(M>s)&(M<s+dur);y=x-m*dep*nf;t,v,se=zfast(M,y,e,nf,gi,night,gi.max()+1);z=9
        for D,(w0,mm,ee,n) in Z.windows(t,v,se).items():
            q=(w0+D>s)&(w0<s+dur)
            if q.any(): z=min(z,(mm/ee)[q].min())
        hit+=z<thr
        if m.any(): seen+=1;hs+=z<thr
    return k,dep,dur,round(thr,2),hit/NT,round(hs/max(1,seen),3),seen,NT
if __name__=="__main__":
    R=json.load(open("atlas_results.json"));J=[]
    for k in sys.argv[1]:
        thr=min(v["deepest"][0] for n,v in R.items() if n[0]==k)-.1;J+=[(k,d,t,thr,int(d*100)*1000+t) for d in (.1,.2,.3,.45) for t in (1,7,30,90,180)]
    with Pool(2) as p: O=pd.DataFrame(p.map(trial,J,chunksize=1),columns="star depth days threshold recovered_any_time recovered_if_observed n_observed trials".split())
    f="atlas_injections.csv"
    try: P=pd.read_csv(f);O=pd.concat([P[~P.star.isin(list(sys.argv[1]))],O])
    except FileNotFoundError: pass
    O.to_csv(f,index=False);print(O.pivot_table(index=["star","depth"],columns="days",values="recovered_any_time"))
