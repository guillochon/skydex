"""Figure: the whole record, and the old record slid forward by whole periods onto the 2010-2024 light curve."""
import os;os.chdir(os.path.dirname(os.path.abspath(__file__)))
import pandas as pd,numpy as np,matplotlib,sys;matplotlib.use("Agg");import matplotlib.pyplot as plt
P=float(sys.argv[1]) if len(sys.argv)>1 else 22.5;T=pd.read_csv("seasons.csv");gg=pd.read_csv("gaia_ep.csv")
pl=T[T.source=="DASCH"];sv=T[T.source.str.contains("UKST|DENIS|2MASS")];op=T[T.source.str.contains("DECam|SkyMapper|ATLAS")];wi=T[T.source.str.contains("WISE")]
B,O,A="#257de0","#f47230","#00b894";plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.edgecolor":"#bbbbbb","axes.labelcolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
f,(a,b)=plt.subplots(2,1,figsize=(9,7.4),constrained_layout=True)
def modern(x):
    x.plot(gg.t,gg.g_mag-15.18,"o",ms=5,color=O,mec="w",mew=.5,label="Gaia, SkyMapper, DECam, ATLAS",zorder=4);x.errorbar(op.yr,op.fainter,op.err,fmt="o",ms=6,color=O,mec="w",mew=.6,lw=1,zorder=4)
    x.errorbar(wi.yr,wi.fainter,wi.err,fmt="D",ms=5.5,color=A,mec="w",mew=.6,lw=1,label="WISE 3.4 µm, dust glow removed",zorder=3)
def oldp(x,q,k,lab=None,m="s"):
    lim=q.fainter>=2.95;x.errorbar(q.yr[~lim]+k*P,q.fainter[~lim],q.err[~lim],fmt=m,ms=6.5,color=B,mec="w",mew=.6,lw=1,label=lab,zorder=5);x.plot(q.yr[lim]+k*P,q.fainter[lim],"v",ms=7,color=B,mec="w",mew=.6,zorder=5)
modern(a);oldp(a,pl,0,"Harvard plates, season means");oldp(a,sv,0,"UK Schmidt, DENIS, 2MASS",m="^")
a.set_xlim(1893,2031);a.set_title("Brightness of Gaia DR4 5834715721684869120, 1896–2026",loc="left",color="#191919",fontsize=11,weight="bold")
modern(b)
for k in(5,4,3,1):
    for q,m in((pl,"s"),(sv,"^")):
        z=q[(q.yr+k*P).between(2009.5,2030)&~((q.yr+(k-1)*P).between(2009.5,2030))] if k!=1 else q[(q.yr+k*P).between(2009.5,2030)]
        oldp(b,z,k,None,m)
b.set_xlim(2005,2030);b.set_title(f"The 1902–2000 record (blue) slid forward by whole steps of {P} years",loc="left",color="#191919",fontsize=11,weight="bold")
for x in(a,b):
    x.set_ylim(3.35,-.75);x.axhline(0,color="#bbbbbb",lw=1);x.grid(axis="y",color="#eeeeee");x.set_axisbelow(True);x.spines[["top","right"]].set_visible(False);x.set_ylabel("Magnitudes below normal light")
b.set_xlabel(f"Year (blue points: year plus {P} × 1, 3, 4 or 5)")
a.plot([],[],"v",ms=7,color=B,label="Not detected (fainter than this)");a.legend(loc="lower left",frameon=False,fontsize=8,bbox_to_anchor=(.42,.12));f.savefig("figure.png",dpi=125)
from PIL import Image;Image.open("figure.png").convert("RGB").save("figure.webp",quality=85);import os;print(os.path.getsize("figure.webp"))
