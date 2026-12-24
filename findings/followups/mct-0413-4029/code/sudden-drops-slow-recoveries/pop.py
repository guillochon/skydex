"""Rate of drop-and-slow-recovery in ZTF against temperature. Rule: point scatter < 0.015 mag in g and r, drop >= 0.04 mag in both, drop >= 2 x largest rise."""
import pandas as pd,numpy as np
from scipy.stats import fisher_exact
R=pd.read_csv("saw.csv");q=R[(R.zr_p2p<.015)&(R.zg_p2p<.015)];print(len(R),len(q))
for thr in(.03,.04,.05):
    h=q[(q["drop"]>=thr)&(q["drop"]>=2*q.rise)];t=q[(q.rise>=thr)&(q.rise>=2*q["drop"])]
    a,b=(h.TeffH>=35000).sum(),(h.TeffH<35000).sum();A,B=(q.TeffH>=35000).sum(),(q.TeffH<35000).sum();print(thr,"hot %d/%d cool %d/%d p=%.1e; mirror (sudden rises) %d"%(a,A,b,B,fisher_exact([[a,A-a],[b,B-b]])[1],len(t)))
    if thr==.03: print(h.sort_values("drop")[["source_id","drop","when","rise","TeffH","Gmag"]].round(3).to_string())
print((q.TeffH>=35000).groupby(pd.cut(q.TeffH,[18000,22000,28000,35000,45000,60000,140000])).size())
