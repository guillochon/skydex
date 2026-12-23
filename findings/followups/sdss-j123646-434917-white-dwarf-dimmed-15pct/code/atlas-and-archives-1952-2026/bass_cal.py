"""BASS/MzLS single frames: calibrate each frame to PS1 mean magnitudes with a zero point + colour term; compare the target with stars of similar brightness."""
import pandas as pd,numpy as np
from astropy.coordinates import SkyCoord;import astropy.units as u;from forced import G,SID
A=pd.read_csv("nl_raw.csv");P=pd.read_csv("ps1_wide.csv");cg=SkyCoord(G.ra,G.dec,unit="deg");cp=SkyCoord(P.raMean,P.decMean,unit="deg");i,d,_=cg.match_to_catalog_sky(cp)
for b in "gri": G[b]=np.where((d.arcsec<1)&(P[b+"MeanPSFMag"].values[i]>0),P[b+"MeanPSFMag"].values[i],np.nan)
print("PS1 coverage",G.g.notna().sum(),len(G));it=int(np.where(G.source_id==SID)[0][0])
if np.isnan(G.g[it]): G.loc[it,["g","r","i"]]=[19.421,19.476,19.593]
OUT=[]
for (f,b,mjd),t in A.groupby(["file","band","mjd"]):
    ref={"g":"g","bokr":"r","zd D":"i"}[b];t=t.set_index("i");t["m"]=-2.5*np.log10(t.flux.where(t.flux>0));t["ref"]=G[ref][t.index];t["c"]=(G.g-G.r)[t.index] if ref!="i" else (G.r-G.i)[t.index]
    s=t[t.iso&t.ref.between(16.8,20.6)&t.c.between(-.6,1.1)&(t.err/t.flux<.15)&(t.index!=it)&(t.vf!="VARIABLE")];k=np.ones(len(s),bool)
    for _ in range(6):
        c=np.polyfit(s.c[k],(s.ref-s.m)[k],1);r=s.ref-s.m-np.polyval(c,s.c);k=abs(r)<3*max(1.48*np.median(abs(r[k])),.02)
    x=t.loc[it];mag=x.m+np.polyval(c,x.c);cs=s[s.ref.between(18.9,20.1)];rc=(cs.ref-cs.m-np.polyval(c,cs.c))
    print(f,b,round(mjd,2),"n",k.sum(),"zp rms bright %.3f"%r[k&(s.ref<18.9)].std(),"star-PS1 %+.3f +- %.3f"%(mag-x.ref,1.0857*x.err/x.flux),"similar comps sd %.3f n=%d"%(1.48*np.median(abs(rc-np.median(rc))),len(cs)))
    OUT.append(dict(mjd=round(mjd,4),frame=f,inst="Mosaic-3 z" if b=="zd D" else "90Prime "+b.replace("bokr","r"),band={"g":"g","bokr":"r","zd D":"z"}[b],mag_minus_ps1=round(mag-x.ref,3),err_formal=round(1.0857*x.err/x.flux,3),comp_sd=round(1.48*np.median(abs(rc-np.median(rc))),3),n_comp=len(cs)))
O=pd.DataFrame(OUT).sort_values("mjd")
O["rel_same_band"]=[round(10**(-.4*(v.mag_minus_ps1-O.mag_minus_ps1[(O.band==v.band)&(O.index!=k)].mean())),3) for k,v in O.iterrows()]
O.to_csv("bass_mzls.csv",index=False);print(O.to_string())
