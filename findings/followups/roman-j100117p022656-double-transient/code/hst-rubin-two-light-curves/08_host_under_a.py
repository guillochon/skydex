# host light under A in the HST aperture, from mean of the Oct+Nov Roman F062 images: annulus-consistent r=0.15" apertures
import pickle,glob,numpy as np
from rphot import apf,D,P
for r in(.15,.2):
  for k,(ra,de) in P.items():
    v=[]
    for o in D:
        if o['name'].endswith('f062') and o['start']<'2026-12':
            q=np.hypot((o['ra']-ra)*np.cos(np.radians(de)),o['dec']-de);j=np.unravel_index(q.argmin(),q.shape)
            J=np.array([[(o['ra'][j[0],j[1]+1]-o['ra'][j]),(o['ra'][j[0]+1,j[1]]-o['ra'][j])],[(o['dec'][j[0],j[1]+1]-o['dec'][j]),(o['dec'][j[0]+1,j[1]]-o['dec'][j])]]);dx,dy=np.linalg.solve(J,[ra-o['ra'][j],de-o['dec'][j]]);v.append(apf(o['im'],j[1]+dx,j[0]+dy,r/.11)[0])
    print(r,k,'raw aperture nJy',np.mean(v).round(1),'+-',(np.std(v,ddof=1)/len(v)**.5).round(1))
