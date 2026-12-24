"""Injection test of the ZTF search: a 0.07 mag drop with a 2-year recovery at a random date (and its mirror image, a sudden rise with a slow fade) added to quiet cool white dwarfs."""
import json,glob,numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
import ztfan,saw
def one(a):
    s,sd=a;rng=np.random.default_rng(sd);J=json.load(open(f"zt/{s}.json"));t0=rng.uniform(58600,60700);o=[]
    for sign in(1,-1):
        K={}
        for k,v in J.items(): K[k]=dict(meta=v["meta"],lc=[dict(q,mag=q["mag"]+sign*(.07*np.exp(-(q["mjd"]-t0)/730) if q["mjd"]>t0 else 0)) for q in v["lc"]])
        B={}
        for f in("zr","zg"):
            b=ztfan.binned(K,f,20.)
            if b is None or len(b)<15: return None
            B[f]=saw.jumps(b)
            if len(B[f])<5: return None
        r,g=B["zr"],B["zg"];gi=np.interp(r[:,0],g[:,0],g[:,1]);near=np.array([abs(g[:,0]-t).min()<.12 for t in r[:,0]])
        if near.sum()<5: return None
        r,gi=r[near],gi[near];q=np.where(np.sign(r[:,1])==np.sign(gi),np.sign(gi)*np.minimum(abs(r[:,1]),abs(gi)),0);u,d=q.max(),-q.min();o.append((u>=.04 and u>=2*d) if sign>0 else (d>=.04 and d>=2*u))
    return o
if __name__=="__main__":
    R=pd.read_csv("saw.csv");q=R[(R.zr_p2p<.015)&(R.zg_p2p<.015)&(R["drop"]<.02)].sample(300,random_state=3)
    with ProcessPoolExecutor(3) as p: r=[x for x in p.map(one,zip(q.source_id,range(300)),chunksize=10) if x]
    r=np.array(r);print(len(r),"recovered drops",r[:,0].mean(),"recovered mirror rises",r[:,1].mean())
