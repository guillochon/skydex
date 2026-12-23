"""Three panels: brightness 2010-2026, December 2019 as seen by TESS and four other surveys, and the fade of 24 September 2012. Reads the CSVs beside it; writes figure.webp."""
import io,json,numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from PIL import Image
INK,MUT,GRID="#191919","#666666","#e6e6e6";COL=dict(PTF="#257de0",ZTF="#f47230",ATLAS="#00a07a",Gaia="#8a4fd0");MK=dict(PTF="o",ZTF="^",ATLAS="s",Gaia="D")
plt.rcParams.update({"font.size":10,"axes.edgecolor":GRID,"axes.labelcolor":INK,"xtick.color":MUT,"ytick.color":MUT,"text.color":INK,"axes.spines.top":False,"axes.spines.right":False})
yr=lambda m:2000+(np.asarray(m,float)-51544.5)/365.25
S=pd.read_csv("star_nights.csv");E=pd.read_csv("events.csv");T=pd.read_csv("tess_6h.csv");P=pd.read_csv("ptf_2012_09_24.csv")
fig=plt.figure(figsize=(9.8,8.2),dpi=120);g=fig.add_gridspec(2,2,height_ratios=[1.1,1],hspace=.36,wspace=.22,width_ratios=[1.35,1]);a=fig.add_subplot(g[0,:]);b=fig.add_subplot(g[1,0]);c=fig.add_subplot(g[1,1])
red=S.band.isin(["r","o","G"])
for ax in(a,b,c):ax.axhline(100,color=MUT,lw=.8,zorder=1);ax.grid(axis="y",color=GRID,lw=.7);ax.set_axisbelow(True)
for s in("PTF","Gaia","ZTF","ATLAS"):
    q=S[(S.survey==s)&red&~S.dip&(S.err<.07)];a.plot(yr(q.mjd),100*(1-q.loss),MK[s],color=COL[s],ms=2.6,alpha=.45,mew=0,zorder=2)
    q=S[(S.survey==s)&S.dip&~S.secure];a.errorbar(yr(q.mjd),100*(1-q.loss),100*q.err,fmt=MK[s],color=COL[s],ms=6.5,mfc="white",mec=COL[s],mew=1.3,elinewidth=1,zorder=3)
    q=S[(S.survey==s)&S.dip&S.secure];a.errorbar(yr(q.mjd),100*(1-q.loss),100*q.err,fmt=MK[s],color=COL[s],ms=6.5,mec="white",mew=.7,elinewidth=1,zorder=4)
    a.plot([],[],MK[s],color=COL[s],ms=7,label=dict(PTF="PTF (new)",ZTF="ZTF",ATLAS="ATLAS (new)",Gaia="Gaia DR4")[s])
a.set_ylim(15,130);a.set_xlim(2010,2027.4);a.set_xticks(range(2010,2028,2));a.set_ylabel("Brightness (% of normal)");a.legend(frameon=False,ncol=4,loc="upper center",fontsize=9.5,bbox_to_anchor=(.5,1.02))
a.set_title("Dips since 2011: secure (large, filled) and candidate (large, open)",loc="left",fontsize=11,fontweight="bold",pad=12)
for x,y,t,h in((2011.75,50,"Jul 2011",  "left"),(2012.9,79,"Jun-Sep 2012","left"),(2020.15,30,"Dec 2019","left"),(2023.1,45,"Dec 2022","left"),(2024.75,55,"Oct 2024","right"),(2027.3,72,"Dec 2026","right")):a.annotate(t,(x,y),fontsize=9,ha=h,color=INK)
t=T[T.sector==19];d0=58818;b.plot(t.mjd,100*(1+t.rot90),color="#c9c9c9",lw=1);b.plot(t.mjd,100*(1+t.rot180),color="#c9c9c9",lw=1);b.plot(t.mjd,100*(1+t.rot270),color="#c9c9c9",lw=1,label="TESS, positions beside the star")
gap=np.where(np.diff(t.mjd)>.6)[0]
for i,k in enumerate(np.split(np.arange(len(t)),gap+1)):b.plot(t.mjd.values[k],100*(1+t.star.values[k]),color=INK,lw=2,label="TESS at the star (new)" if i==0 else None,zorder=3)
for s in("ATLAS","ZTF","Gaia"):
    q=S[(S.survey==s)&red&S.mjd.between(58815,58841)];b.errorbar(q.mjd,100*(1-q.loss),100*q.err,fmt=MK[s],color=COL[s],ms=6.5,mec="white",mew=.7,elinewidth=1,zorder=4)
b.set_ylim(15,130);b.set_xlim(58815.3,58841);b.set_xticks([58818,58823,58828,58833,58838]);b.set_xticklabels(["1 Dec","6 Dec","11 Dec","16 Dec","21 Dec"]);b.set_ylabel("Brightness (% of normal)");b.legend(frameon=False,fontsize=8.5,loc="upper left",ncol=1,bbox_to_anchor=(0,1.02));b.set_title("December 2019",loc="left",fontsize=11,fontweight="bold")
m0=P.mjd.min()
for s,q in P.groupby("star"):
    q=q.sort_values("mjd");x=(q.mjd-m0)*1440
    if s=="target":c.errorbar(x,100*q.rel,100*q.err,fmt="-o",color=COL["PTF"],lw=2,ms=8,mec="white",mew=.8,zorder=4)
    else:c.plot(x,100*q.rel,color="#c9c9c9",lw=1)
c.annotate("the star",(60,72),color=INK,fontsize=9.5,ha="right");c.annotate("15 comparison stars",(3,109),color=INK,fontsize=9)
c.set_ylim(60,115);c.set_xlim(-5,93);c.set_xticks([0,30,60,90]);c.set_xlabel("Minutes after 05:18 UT");c.set_title("PTF, 24 September 2012",loc="left",fontsize=11,fontweight="bold")
B=io.BytesIO();fig.savefig(B,format="png",bbox_inches="tight",facecolor="white");Image.open(B).convert("RGB").save("figure.webp",quality=86,method=6);Image.open("figure.webp").save("figure_check.png")
