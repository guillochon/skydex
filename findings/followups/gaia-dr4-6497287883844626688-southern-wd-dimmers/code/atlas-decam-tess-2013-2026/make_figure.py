"""Figure from the small tables in this folder. Output: figure.webp"""
import numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from PIL import Image
INK,INK2,GRID,SURF="#0b0b0b","#52514e","#e4e3df","#fcfcfb";BLUE,ORANGE,GREY="#257de0","#f47230","#8a8984"
plt.rcParams.update({"font.size":10,"font.family":"sans-serif","text.color":INK,"axes.labelcolor":INK2,"xtick.color":INK2,"ytick.color":INK2,"axes.edgecolor":"#c3c2b7","figure.facecolor":SURF,"axes.facecolor":SURF,"savefig.facecolor":SURF})
yr=lambda m:2000+(np.asarray(m,float)-51544.5)/365.25
E={k:pd.read_csv(f"epochs_{k}.csv") for k in "AC"};T=pd.read_csv("atlas_60d.csv")
def pts(a,x,y,e,m,c,l,s=5.5,z=3,fill=True): a.errorbar(x,y,e,fmt=m,ms=s,mfc=c if fill else SURF,mec=SURF if fill else c,mew=.6 if fill else 1.2,ecolor=c,elinewidth=.8,lw=0,label=l,zorder=z)
def style(a): a.grid(axis="y",color=GRID,lw=.8);a.set_axisbelow(True);[a.spines[s].set_visible(False) for s in ("top","right")];a.set_ylabel("Brightness (% of normal)");a.axhline(100,color="#c3c2b7",lw=1,zorder=1)
def star(a,k,cut=.1):
    d=E[k][E[k].err<cut];x=yr(d.mjd);y=d.pct;e=.921*d.err*d.pct
    for s,m,c,l,f in (("Gaia","o",GREY,"Gaia DR4 (published)",True),("SkyMapper","^",GREY,"SkyMapper (published nights, measured again)",False),("DECam","D",ORANGE,"DECam images (new)",True)):
        q=((d.survey==s)&d.band.isin(list("Ggri"))).values;pts(a,x[q],y[q],e[q],m,c,l,z=3 if s!="DECam" else 5,fill=f,s=5 if s=="Gaia" else 6)
    t=T[T.name==k+"_star"];t=t[t.err<8];pts(a,yr(t.mjd),t.pct,t.err,"s",BLUE,"ATLAS, 60-day averages (new)",z=4)
f=plt.figure(figsize=(11,9.6));G=f.add_gridspec(3,1,height_ratios=[1,1,1],hspace=.42);A=[f.add_subplot(G[i]) for i in range(3)]
a=A[0];star(a,"A");a.set_xlim(2013.5,2027.1);a.set_ylim(42,113);a.set_title("Star A (…4626688): one deep fade in 2018, a shallower one in 2019, no repeat seen since 2022",loc="left",fontsize=11,color=INK)
a.annotate("May 2018",(2018.36,56),xytext=(2016.6,56),color=INK2,va="center",arrowprops=dict(arrowstyle="-",color=INK2,lw=.8));a.annotate("April 2019",(2019.29,79),xytext=(2019.75,66),color=INK2,va="center",arrowprops=dict(arrowstyle="-",color=INK2,lw=.8))
a.axvspan(2020.08,2022.07,color=GRID,alpha=.6,lw=0,zorder=0);a.text(2021.07,49,"almost no data",ha="center",color=INK2,fontsize=9);h,l=a.get_legend_handles_labels();f.legend(h,l,loc="upper center",ncol=4,frameon=False,fontsize=9.5,bbox_to_anchor=(.5,.945),handletextpad=.3,columnspacing=1.6)
a=A[1];d=E["A"];d=d[d.err<.1]
for s,m,c,fl in (("Gaia","o",GREY,True),("SkyMapper","^",GREY,False),("DECam","D",ORANGE,True)): q=(d.survey==s)&d.band.isin(list("Ggriz"));x=d.mjd[q]-58242.77;pts(a,x,d.pct[q],.921*d.err[q]*d.pct[q],m,c,None,fill=fl,z=5 if s=="DECam" else 3,s=6)
a.set_xlim(-130,235);a.set_ylim(45,113);a.set_xlabel("Days since 4 May 2018, the first faint measurement",color=INK2);a.set_title("Star A in 2018: the fade begins within 21 days, lasts about six months",loc="left",fontsize=11,color=INK)
a.annotate("last normal, 14 April",(-20.6,106),xytext=(-75,88),color=INK2,ha="center",arrowprops=dict(arrowstyle="-",color=INK2,lw=.8));a.annotate("normal again, 8 November",(187.4,99),xytext=(180,82),color=INK2,ha="center",arrowprops=dict(arrowstyle="-",color=INK2,lw=.8))
a=A[2];star(a,"C",.06);a.set_xlim(2013.5,2027.1);a.set_ylim(74,128);a.set_title("Star C (…3117312): irregular changes over months and years",loc="left",fontsize=11,color=INK)
n=[x for x in T.name.unique() if x.startswith("C_comp")]
if n:
    c=T[T.name.isin(n)];c=c[c.err<8].assign(b=lambda v:(v.mjd/60).round()).groupby("b").agg(mjd=("mjd","mean"),lo=("pct","min"),hi=("pct","max")).query("mjd>0");brk=np.where(np.diff(c.mjd)>150)[0]+1
    for j,i in enumerate(np.split(np.arange(len(c)),brk)): a.fill_between(yr(c.mjd.values[i]),c.lo.values[i],c.hi.values[i],color=BLUE,alpha=.18,lw=0,zorder=0,label=f"range of {len(n)} comparison stars in ATLAS" if j==0 else None)
    h,l=a.get_legend_handles_labels();i=[j for j,x in enumerate(l) if "range" in x];a.legend([h[j] for j in i],[l[j] for j in i],loc="upper right",frameon=False,fontsize=9)
for a in A: style(a)
A[2].set_ylabel("Brightness (% of average)")
for a in (A[0],A[2]): a.set_xticks(range(2014,2028,2))
f.savefig("figure.png",dpi=110,bbox_inches="tight");im=Image.open("figure.png").convert("RGB");im.save("figure.webp",quality=82,method=6);import os;print(im.size,os.path.getsize("figure.webp")//1024,"KB")
