"""Forced photometry on public ZTF science images taken after the light-curve release ends; same-frame zero points from the target's neighbours' PS1 magnitudes with a colour term."""
import glob,os,numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
from multiprocessing import Pool
from astropy.io import fits;from astropy.wcs import WCS;from astropy.coordinates import SkyCoord
from forced import *
P=pd.read_csv("ps1_wide.csv");i,d,_=SkyCoord(G.ra,G.dec,unit="deg").match_to_catalog_sky(SkyCoord(P.raMean,P.decMean,unit="deg"))
for b in "gri": G[b]=np.where((d.arcsec<1)&(P[b+"MeanPSFMag"].values[i]>0),P[b+"MeanPSFMag"].values[i],np.nan)
it=int(np.where(G.source_id==SID)[0][0]);G.loc[it,["g","r","i"]]=[19.421,19.476,19.593]
def one(f):
    try:
        h=fits.open(f)[0];H=h.header;r=measure(h.data,WCS(H),H["OBSMJD"],1.01,psfrange=(14.5,18))
        if r is None: return []
        T,fw,n,_=r;b=os.path.basename(f).split("_")[1][1];T=T.set_index("i");T["m"]=-2.5*np.log10(T.flux.where(T.flux>0));T["ref"]=G[b][T.index];T["c"]=(G.g-G.r)[T.index]
        s=T[T.iso&T.ref.between(14.5,18.8)&T.c.between(-.6,1.2)&T.m.notna()];k=np.ones(len(s),bool)
        for _ in range(5): c=np.polyfit(s.c[k],(s.ref-s.m)[k],1);q=s.ref-s.m-np.polyval(c,s.c);k=abs(q)<3*max(1.48*np.median(abs(q[k])),.02)
        T["f"]=T.flux*10**(-.4*(np.polyval(c,T.c.fillna(.5))+0-T.ref));T["ef"]=T.err*T.f/T.flux
        o=T[((T.index==it)|(T.iso&T.ref.between(19,19.9)&(T.vf!="VARIABLE")))][["f","ef","ref"]].reset_index();o["mjd"]=H["OBSMJD"];o["b"]=b;o["file"]=os.path.basename(f);o["ml"]=H.get("MAGLIM");o["nz"]=int(k.sum());return o.to_dict("records")
    except Exception as e: print(f,repr(e)[:80]);return []
if __name__=="__main__":
    with Pool(5) as p: A=pd.DataFrame([x for y in p.map(one,glob.glob("ztfim/*.fits")) for x in y])
    A.to_csv("ztfim_phot.csv",index=False);A["win"]=np.where(A.mjd>60853,"new","ref")
    s=A[A.i==it].sort_values("mjd");print(s[["mjd","b","f","ef","ml","nz"]].round(3).to_string())
    w=lambda g:pd.Series(dict(n=len(g),f=np.average(g.f,weights=g.ef**-2.),e=(g.ef**-2.).sum()**-.5));s["mon"]=s.mjd//30*30
    print(s.groupby(["win","b"]).apply(w));print(s.groupby("mon").apply(w))
    C=A[A.i!=it].groupby(["win","i"]).apply(w).reset_index();print(C.groupby("win").f.agg(["median","std","size"]))
