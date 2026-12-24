"""PS1 single-epoch detections tied image by image to Gaia; yearly means for target and control stars."""
from tie import *;from scipy.spatial import cKDTree
p=pd.read_csv('ps1_det.csv');p=p[(p.psfQfPerfect>.9)&(p.psfFlux>0)&(p.raErr>0)].copy();p['t']=2000+(p.obsTime-51544.5)/365.25;h=g[g.pmra.notna()]
R=[];C=controls()
for im,e in p.groupby('imageID'):
    d=e.t.iloc[0]-2017.5;X=np.column_stack([(h.ra-RA0)*cd*3600+h.pmra*d/1e3,(h.dec-DE0)*3600+h.pmdec*d/1e3]);r,i=cKDTree(X).query(np.column_stack([(e.ra-RA0)*cd*3600,(e.dec-DE0)*3600]));k=r<.7;q=e[k].copy();q['source_id']=h.index.values[i[k]];q['ex']=q.raErr*1e3;q['ey']=q.decErr*1e3;q=q.drop_duplicates('source_id')
    if len(q)<20:continue
    for z in tie(prep(q),[TID]+C,sys=6):R.append((im,q.t.iloc[0],e.filterID.iloc[0])+z)
R=pd.DataFrame(R,columns='img t band star x y et ex G col n f'.split());R.to_csv('tied_ps1.csv',index=False)
R['s']=np.hypot(R.ex,8);out=[]
for (st,yr),q in R.groupby(['star',np.floor(R.t+.3)]):
    W=1/q.s**2;v=q
    for _ in range(3):
        mx,my=np.average(v.x,weights=1/v.s**2),np.average(v.y,weights=1/v.s**2);v=q[(abs(q.x-mx)<4*q.s)&(abs(q.y-my)<4*q.s)]
        if len(v)<2:break
    if len(v)<2:continue
    out.append((st,int(yr),len(v),np.average(v.t,weights=1/v.s**2),mx,my,(1/v.s**2).sum()**-.5,g.phot_g_mean_mag[st]))
E=pd.DataFrame(out,columns='star yr n t x y s G'.split());E.to_csv('ps1_year.csv',index=False)
for y,q in E.groupby('yr'):
    c=q[(q.star!=TID)&q.G.between(18.8,19.9)];print(y,'ctl',len(c),'med %.1f %.1f mad %.1f %.1f quoted %.1f'%(c.x.median(),c.y.median(),mad(c.x),mad(c.y),c.s.median()),'chi',round(mad(c.x/c.s),2),round(mad(c.y/c.s),2),q[q.star==TID][['n','t','x','y','s']].round(2).values)
