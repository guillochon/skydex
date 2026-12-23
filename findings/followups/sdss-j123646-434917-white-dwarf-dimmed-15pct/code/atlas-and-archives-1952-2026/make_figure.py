"""Three panels: brightness 2010-2026, the 2012 event, and what ATLAS would have detected. Reads the committed CSVs; writes figure.webp."""
import io,numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from PIL import Image
INK,MUT,GRID="#191919","#666666","#e6e6e6";BLUE,ORG,AQUA,GREY="#257de0","#f47230","#00b894","#9a9a9a"
plt.rcParams.update({"font.size":10,"axes.edgecolor":GRID,"axes.labelcolor":INK,"xtick.color":MUT,"ytick.color":MUT,"text.color":INK,"axes.spines.top":False,"axes.spines.right":False})
yr=lambda m:2000+(np.asarray(m,float)-51544.5)/365.25
E=pd.read_csv("epochs_pub.csv");E["rel"]=10**(-.4*E.delta);E["er"]=.921*E.err*E.rel;E=E[E.er<.12];A=pd.read_csv("atlas_60d.csv");Z=pd.read_csv("ztf_60d.csv");N=pd.read_csv("ztf_new_nights.csv");P=pd.read_csv("ps1_critical.csv");B=pd.read_csv("bass_mzls.csv");I=pd.read_csv("atlas_injections.csv")
new=P[P.date.isin(["2011-05-20","2012-01-10","2013-01-03"])]
fig=plt.figure(figsize=(9.6,8.4),dpi=120);gs=fig.add_gridspec(2,2,height_ratios=[1.15,1],hspace=.38,wspace=.24);a=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[1,1])
def pts(ax,x,y,e,col,mk,lab,ms=5,z=3): ax.errorbar(x,100*np.asarray(y),100*np.asarray(e),fmt=mk,color=col,ms=ms,elinewidth=1,mec="white",mew=.6,label=lab,zorder=z)
for ax in (a,b):
    ax.axhline(100,color=MUT,lw=.8,zorder=1);ax.grid(axis="y",color=GRID,lw=.7);ax.set_axisbelow(True)
    pts(ax,yr(E.mjd),E.rel,E.er,GREY,"o","Published (PTF, Pan-STARRS, Gaia)",4.5,2)
pts(a,yr(new.mjd),new.rel,new.err,ORG,"D","New: Pan-STARRS, BASS/MzLS, ZTF images",6,5);pts(a,yr(B.mjd),B.rel_same_band,.921*B.comp_sd,ORG,"D",None,5,5)
pts(a,[yr(N.mjd.mean())],[np.average(N.rel,weights=N.err**-2.)],[(N.err**-2.).sum()**-.5],ORG,"D",None,6,6)
pts(a,yr(A.mjd),A.rel,A.err,BLUE,"s","New: ATLAS, 60-day means",5,4);pts(a,yr(Z.mjd),Z.rel,Z.err,AQUA,"^","ZTF light curve, 60-day means",5,3)
a.set_ylim(20,150);a.set_xlim(2009.8,2027.2);a.set_ylabel("Brightness (% of normal)");a.set_xticks(range(2010,2028,2));a.legend(frameon=False,ncol=2,fontsize=9,loc="upper right",labelcolor=INK)
a.annotate("2012",(2012.45,50),color=INK,fontsize=10);a.annotate("2018",(2018.8,82),color=INK,fontsize=10,ha="left");a.set_title("No repeat of either dimming seen through December 2026",loc="left",fontsize=11,fontweight="bold")
pts(b,yr(new.mjd),new.rel,new.err,ORG,"D",None,7,5);b.set_xlim(2010.9,2013.6);b.set_ylim(20,150);b.set_xticks([2011,2012,2013]);b.set_ylabel("Brightness (% of normal)");b.set_title("The 2012 event, with new nights in orange",loc="left",fontsize=11,fontweight="bold")
for _,r in new.iterrows(): b.annotate(pd.Timestamp(r.date).strftime("%d %b %Y").lstrip("0"),(yr(r.mjd),100*(r.rel-r.err)-7 if r.rel<.8 else 100*(r.rel+r.err)+3),ha="center",fontsize=9)
q=I[I.range=="since_mid2025"].sort_values("depth")
for d,col in ((135,"#0e3d7e"),(43,"#257de0"),(20,"#84b9f3")):
    k=q[q.days==d];c.plot(100*k.depth,100*k.recovered_any_time,"-o",color=col,lw=2,ms=6,mec="white",mew=.8);c.annotate(f"{d} days",(100*k.depth.iloc[-1]+1,100*k.recovered_any_time.iloc[-1]),va="center",fontsize=9)
c.set_xlim(5,55);c.set_ylim(0,105);c.grid(axis="y",color=GRID,lw=.7);c.set_xlabel("Depth of injected dip (%)");c.set_ylabel("Recovered by ATLAS (%)");c.set_title("Dips ATLAS would see, since mid-2025",loc="left",fontsize=11,fontweight="bold")
buf=io.BytesIO();fig.savefig(buf,format="png",bbox_inches="tight",facecolor="white");Image.open(buf).convert("RGB").save("figure.webp",quality=88,method=6);Image.open("figure.webp").save("figure_check.png")
