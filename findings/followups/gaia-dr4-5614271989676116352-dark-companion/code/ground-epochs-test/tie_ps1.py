import numpy as np,pandas as pd;from tie import *;from scipy.spatial import cKDTree
p=pd.read_csv('ps1_det.csv');p=p[(p.psfQfPerfect>.9)&(p.psfFlux>0)].copy();p['t']=2000+(p.obsTime-51544.5)/365.25;h=g[np.isfinite(g.pmra)]
dt=p.t.values;X=np.column_stack([(h.ra-RA0)*cd*3600,(h.dec-DE0)*3600]);T=cKDTree(X);x=np.column_stack([(p.ra-RA0)*cd*3600,(p.dec-DE0)*3600]);d,i=T.query(x);p=p[d<.6].copy();p['source_id']=h.index.values[i[d<.6]]
p['ex']=p.raErr*1e3;p['ey']=p.decErr*1e3;C=controls();print('dets',len(p),'images',p.imageID.nunique(),'raErr med',p.ex.median(),'target',(p.source_id==TID).sum());rows=[]
for im,e in p.groupby('imageID'):
    if TID not in e.source_id.values or len(e)<30:continue
    zx,zy=zen(e.obsTime.iloc[0],20.707,-156.256)
    for r in tie(prep(e),[TID]+C):rows.append(('ps1',im,'grizy'[e.filterID.iloc[0]-1],e.t.iloc[0],0,zx,zy)+r)
R=pd.DataFrame(rows,columns='sv img band t fwhm zx zy star x y s f n'.split());R.to_csv('tied_ps1.csv',index=False);c=R[R.star!=TID];q=c.groupby('img').agg(t=('t','first'),band=('band','first'),n=('x','size'),mx=('x','median'),my=('y','median'),sx=('x',lambda v:1.48*np.median(abs(v-v.median()))),sy=('y',lambda v:1.48*np.median(abs(v-v.median()))));print(len(q),q[['mx','my','sx','sy']].median());print(q.join(R[R.star==TID].set_index('img')[['x','y']]).sort_values('t').round(1).to_string())
