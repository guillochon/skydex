"""Controls: extra point sources at blank positions 8.8" from the bright star, plus the constant neighbour 8.1" from the target; injected target at the 2010 flux recovered in the 2021 frames is covered by linearity"""
import numpy as np,pandas as pd,sys
from wise import *
b=int(sys.argv[1]);O=[]
gi=g0.reset_index(drop=True);i=int(gi.sep.values.argmin());k=int(np.argmin(abs(gi.g.values-13.871)));n=int(np.argmin(abs(gi.g.values-15.855)))
bra,bde=gi.ra[k],gi.dec[k];pa0=np.degrees(np.arctan2((RA-bra)*cd,DE-bde))
for e in range(23):
    im,w,y0,mj=load(e,b);im=np.nan_to_num(im);P,*_=psf(im,w,y0,b);yr=2000+(mj-51544.5)/365.25
    for dp in (None,80,120,160,200,240,280):
        if dp is None: ra,de=gi.ra.values,gi.dec.values
        else:
            a=np.radians(pa0+dp);ra=np.r_[gi.ra,bra+8.82/3600*np.sin(a)/cd];de=np.r_[gi.dec,bde+8.82/3600*np.cos(a)]
        x,y=w.all_world2pix(ra,de,0);y=y-y0;p,s,ox,oy,res,D=fit(im,x,y,x[i],y[i],P)
        if dp is None: base=p;O.append((e,yr,"target",p[i]));O.append((e,yr,"nbr",p[n]))
        else: O.append((e,yr,f"blank{dp}",p[len(gi)]))
O=pd.DataFrame(O,columns=["e","yr","s","f"]);t=O.pivot(index="e",columns="s",values="f");t["yr"]=O.groupby("e").yr.first();t.to_csv(f"wise_ctl_w{b}.csv");print(t.round(1).to_string());print(t.std().round(0).to_string());print("dim(e0-4) minus bright(e14-22):");print((t.loc[14:22].mean()-t.loc[0:4].mean()).round(0).to_string())
