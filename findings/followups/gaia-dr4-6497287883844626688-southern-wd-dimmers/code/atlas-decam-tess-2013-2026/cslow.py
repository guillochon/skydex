"""Slow variation of star C in ATLAS against its comparison stars: means over the seasons, by site. -> c_slow.json"""
import json,os,sys,numpy as np,pandas as pd
import atlas_analyze as Z
B=[57600,57950,58200,58380,58560,58800,59150,59500,59607,59950,60300,60650,61000,61400];O={}
for n in [x for x in Z.T.index if x[0]==(sys.argv[1] if len(sys.argv)>1 else "C") and os.path.exists(f"lc/{x}_diff.csv")]:
    d,_=Z.load(n);N=Z.zero(d);r=[]
    for a,b in zip(B[:-1],B[1:]):
        g=N[(N.t>=a)&(N.t<b)];r.append(None if len(g)<5 else [round(100*float(np.average(g.rel,weights=g.e**-2)),1),round(100*float((g.e**-2).sum()**-.5),1),len(g)])
    O[n]=r;print(n.ljust(8)," ".join("   -   " if x is None else f"{x[0]:+5.1f}±{x[1]:.1f}" for x in r))
O["edges_mjd"]=B
if len(sys.argv)<2: json.dump(O,open("c_slow.json","w"),indent=1)
