"""TESS injections made in the raw aperture series, before detrending and nuisance regression. Six dips per run, 2.2 d apart at least; same cleaning and threshold (highest upward excursion in any sector) as tesslim.py. -> tess_inject_raw.json"""
import os;os.environ["OPENBLAS_NUM_THREADS"]="1"
import glob,json,numpy as np
from multiprocessing import Pool
import tessred as tr,tesslim_f as T
L=json.load(open("tess_limits.json"))
def job(a):
    k,p,seed=a;f=f"tess/{k}_{p}.fits";_,t,F,x,y,dt=tr.load(f);s,X,B=tr.series(t,F.astype(np.float32),x,y);r=np.random.default_rng(seed);out=[]
    ct,_,_=T.clean(dict(t=t,h=tr.flat(t,s,X),B=B))
    for hrs in (1,2,4):
        for dep in (.2,.3,.4,.5,.6,.8):
            c=[]
            for u in r.permutation(ct):
                if all(abs(u-v)>2.2 for v in c): c.append(u)
                if len(c)==6: break
            z=s.copy()
            for u in c: z[abs(t-u)<hrs/48]-=dep*T.FL[k]
            tt,h,d=T.clean(dict(t=t,h=tr.flat(t,z,X),B=B));m0,m=T.box(tt,h,d,hrs);thr=L[k][f"{hrs}h"]["highest"]
            for u in c:
                w=abs(m0-u)<.1;out.append((k,hrs,dep,bool(w.any() and m[w].min()/T.FL[k]<-thr)))
    return out
if __name__=="__main__":
    import collections
    J=[(k,p,i) for k in "BC" for i,p in enumerate(L[k]["sectors"])]
    with Pool(2) as p: R=sum(p.map(job,J,chunksize=1),[])
    d=collections.defaultdict(list)
    for k,h,dep,ok in R: d[(k,h,dep)].append(ok)
    o={f"{k} {h}h {dep}":[round(float(np.mean(v)),2),len(v)] for (k,h,dep),v in sorted(d.items())};json.dump(o,open("tess_inject_raw.json","w"),indent=1);print(o)
