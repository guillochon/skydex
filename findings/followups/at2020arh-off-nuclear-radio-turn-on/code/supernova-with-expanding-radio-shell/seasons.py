import pandas as pd,numpy as np
d=pd.read_csv('raw/ztf_diff_all.csv');d=d[(d.e>.5)&(d.e<15)&d.f.isin(['zg','zr'])];d['s']=((d.mjd-51544.5)/365.25+2000-.4).astype(int)
for f,q in d.groupby('f'):
    for s,g in q[(q.mjd<58865)|(q.mjd>58990)].groupby('s'):
        w=g.e**-2.;m=(g.uJy*w).sum()/w.sum();c=(((g.uJy-m)/g.e)**2).sum()/max(len(g)-1,1);print(f,s,len(g),'%.1f +- %.1f uJy'%(m,w.sum()**-.5*max(1,c)**.5),'max S/N %.1f'%(g.uJy/g.e).max())
