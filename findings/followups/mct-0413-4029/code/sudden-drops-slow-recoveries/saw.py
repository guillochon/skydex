"""Asymmetry search: for every star, the largest one-off change between the medians of the 200 days before and after a date, in r and g, in 20-day bins.
A sudden drop has a large positive jump J and slow recovery means the largest rise is much smaller."""
import json,glob,os,numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
from ztfan import binned
def jumps(b,win=.7,mn=3):
    y,m=b.y.values,b.m.values;o=[]
    for k in range(1,len(y)):
        t=(y[k-1]+y[k])/2
        if y[k]-y[k-1]>.62: continue
        a=m[(y<t)&(y>t-win)];c=m[(y>t)&(y<t+win)]
        if len(a)>=mn and len(c)>=mn: o.append((t,np.median(c)-np.median(a),y[k]-y[k-1]))
    return np.array(o)
def one(p):
    try:J=json.load(open(p))
    except Exception:return None
    x=dict(source_id=int(os.path.basename(p)[:-5]))
    B={}
    for f in("zr","zg"):
        b=binned(J,f,20.)
        if b is None or len(b)<15: return None
        s=np.diff(b.m.values);x[f+"_p2p"]=1.4826*np.median(abs(s-np.median(s)))/2**.5;B[f]=jumps(b)
        if len(B[f])<5: return None
    r,g=B["zr"],B["zg"];gi=np.interp(r[:,0],g[:,0],g[:,1]);near=np.array([abs(g[:,0]-t).min()<.12 for t in r[:,0]])
    if near.sum()<5: return None
    r,gi=r[near],gi[near];both=np.where(np.sign(r[:,1])==np.sign(gi),np.sign(gi)*np.minimum(abs(r[:,1]),abs(gi)),0)
    i,j=both.argmax(),both.argmin();x.update(n=len(r),drop=both[i],when=r[i,0],drop_r=r[i,1],drop_g=gi[i],rise=-both[j],when_rise=r[j,0]);return x
if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as p: R=[x for x in p.map(one,glob.glob("zt/*.json"),chunksize=20) if x]
    R=pd.DataFrame(R).merge(pd.read_csv("wdvar.csv")[["source_id","Gmag","TeffH","vf","Pwd","BPmag","RPmag","RA_ICRS","DE_ICRS"]],on="source_id");R.to_csv("saw.csv",index=False)
    print(len(R));print(R.sort_values("drop",ascending=False).head(25).round(3).to_string());print("largest rises");print(R.sort_values("rise",ascending=False).head(10)[["source_id","rise","when_rise","drop","TeffH","Gmag"]].round(3).to_string())
