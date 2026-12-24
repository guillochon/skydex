"""ATLAS difference-image forced photometry by season: target, neighbour (a constant star 7.8" away), two blank points, comparison stars.
Zero rows are masked pixels and are dropped. No cut on chi/N: a changing star on an imperfect subtraction always has a high value."""
import pandas as pd,numpy as np,glob,os
def L(k):
    d=pd.read_csv(f"at/{k}_diff.csv",sep=r"\s+").rename(columns={"###MJD":"MJD"});d["yr"]=2000+(d.MJD-51544.5)/365.25
    return d[(d.uJy!=0)&(d.err==0)&(d.duJy<200)&(d.mag5sig>16.5)]
S=[os.path.basename(f)[:-9] for f in sorted(glob.glob("at/*_diff.csv"))];D={k:L(k) for k in S};R=[]
for k in S:
    for F in "oc":
        q=D[k][D[k].F==F];ref=q[(q.yr>2022.9)&(q.yr<2024.6)].uJy.median()
        for h,g in q.groupby((q.yr*4).astype(int)/4):
            if len(g)>=5: R.append(dict(star=k,F=F,quarter=h,yr=g.yr.mean(),n=len(g),dflux=g.uJy.median()-ref,err=1.25*1.48*(g.uJy-g.uJy.median()).abs().median()/g.MJD.astype(int).nunique()**.5))
T=pd.DataFrame(R)
# normal flux of the star from SkyMapper 2019 (g 15.92, r 15.19, i 14.62): c ~ .49g+.51r, o ~ .55r+.45i
N={"c":10**((23.9-(.49*15.92+.51*15.19))/2.5),"o":10**((23.9-(.55*15.19+.45*14.62))/2.5)}
T["fainter"]=np.where(T.star=="target",-2.5*np.log10((1+T.dflux/T.F.map(N)).clip(lower=.02)),np.nan);T.round(3).to_csv("atlas_seasons.csv",index=False);print({k:round(v) for k,v in N.items()})
for F in "oc": print(F);print(T[T.F==F].pivot(index="quarter",columns="star",values="dflux").round(0).to_string());print(T[(T.F==F)&(T.star=="target")][["yr","n","dflux","err","fainter"]].round(2).to_string())
q=D["target"];ref=q[(q.yr>2022.9)&(q.yr<2024.6)].groupby("F").uJy.median();q=q.assign(v=q.uJy-q.F.map(ref));q=q[q.F=="o"]
print(q[(q.yr>2024.4)&(q.yr<2025.35)].groupby(((q.MJD)//10*10).astype(int)).agg(yr=("yr","mean"),n=("v","size"),v=("v","median")).round(2).to_string())
print(q[q.yr>2026.3].groupby((q.MJD//15*15).astype(int)).agg(yr=("yr","mean"),n=("v","size"),v=("v","median")).round(2).to_string())
