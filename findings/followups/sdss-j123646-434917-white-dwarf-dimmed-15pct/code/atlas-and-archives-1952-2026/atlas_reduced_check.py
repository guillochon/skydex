"""Total fluxes on reduced images, per observing season, for the target and comparison stars, as a ratio to each star's own mean: tests whether zeroing each reference period could hide a long fade."""
import pandas as pd,numpy as np,glob,os,json
S=[(57300,57600),(57690,57960),(58100,58285),(58294,58340),(58440,58720),(58790,59060),(59170,59430),(59520,59820),(59890,60170),(60250,60540),(60620,60900),(60980,61260),(61340,61500)]
R={}
for f in sorted(glob.glob("lc/*_reduced.csv")):
    d=pd.read_csv(f,sep=r"\s+");d.columns=[c.lstrip("#") for c in d.columns];d=d[(d.err==0)&(d.duJy>0)&(d.duJy<60)&(d["chi/N"]<8)&(d.mag5sig>17.8)&d.F.isin(["o","c"])];n=os.path.basename(f)[:-12];R[n]={}
    for F,g in d.groupby("F"):
        o=[]
        for a,b in S:
            q=g[(g.MJD>a)&(g.MJD<b)];k=np.ones(len(q),bool)
            if len(q)<8: o.append((np.nan,np.nan));continue
            x=q.uJy.values;e=q.duJy.values
            for _ in range(5): m=np.average(x[k],weights=e[k]**-2.);r=(x-m)/e;s=1.4826*np.median(abs(r[k]));k=abs(r)<4*s
            o.append((m,s*(e[k]**-2.).sum()**-.5))
        o=np.array(o);R[n][F]=o.tolist();w=np.nansum(o[:,0]/o[:,1]**2)/np.nansum(o[:,1]**-2);print(n,F,"mean %.1f"%w,(o[:,0]/w).round(2),"err",(o[:,1]/w).round(2))
json.dump(dict(seasons=S,flux=R),open("atlas_reduced_seasons.json","w"))
