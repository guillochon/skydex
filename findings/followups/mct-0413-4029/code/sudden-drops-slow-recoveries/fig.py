"""Figure: light curves (Gaia black, ZTF r red), MCT 0413-4029 to 2026, and drop against rise for the blind ZTF sample."""
import json,os,numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from ztfan import binned
from gdrop import visits
S=[("PG 1526+014",4417843183603168640),("Ton 1285",3986794909951986432),("WD J0617+3758",955946028012712320),("WD J0115+4014",371910770169171200),("WD J0321+6532",491347046100647040)]
fig=plt.figure(figsize=(11,7.5));a=fig.add_axes([.07,.08,.5,.88]);b=fig.add_axes([.65,.56,.33,.4]);c=fig.add_axes([.65,.08,.33,.37]);rows=[]
for i,(n,s) in enumerate(S):
    z=binned(json.load(open(f"zt/{s}.json")),"zr",30.);o=i*.25
    if os.path.exists(f"ep/{s}.csv"):
        v=visits(pd.read_csv(f"ep/{s}.csv"));k=z[z.y<2020.1];m=np.array([np.interp(y,v.y,v.m) for y in k.y]);v["m"]-=np.median(m-k.m);a.plot(v.y,v.m+o,"k.",ms=5);rows+=[(n,"Gaia G",y,m) for y,m in zip(v.y,v.m)]
    a.plot(z.y,z.m+o,".",c="#c0392b",ms=5);a.text(2014.4,o-.075,n,fontsize=10,weight="bold");rows+=[(n,"ZTF r",y,m) for y,m in zip(z.y,z.m)]
a.set_ylim(1.13,-.13);a.set_xlabel("Year");a.set_ylabel("Magnitudes fainter (each star shifted by 0.25)");a.set_title("Fast drops, slow recoveries: Gaia (black), ZTF r (red)",fontsize=10)
v=visits(pd.read_csv("ep/4841120770494891520.csv"));v["m"]-=v.m[(v.y>2017.5)&(v.y<2018.85)].median();b.plot(v.y,v.m,"k.",label="Gaia");d=pd.read_csv("dc_star.csv");d=d[(d.k=="M")&(d.e<.02)];b.plot(d.yr,d.dm,"s",c="#2471a3",ms=4,label="DECam griz")
q=pd.read_csv("skymapper.csv");q=q[(q.k=="M")&(q.exp>50)];b.errorbar(q.yr,q.off,q.e,fmt="^",c="#1e8449",ms=4,label="SkyMapper uvgr");A=pd.DataFrame([(2019.09,.099),(2019.9,.062),(2020.85,.065),(2021.85,.027),(2022.85,.083),(2023.85,.045),(2024.85,.059),(2025.85,.073),(2026.65,.034)],columns=["y","m"]);b.errorbar(A.y,A.m,.02,fmt="o",c="#d35400",label="ASAS-SN g seasons");b.axhline(0,c=".6",lw=.8);b.invert_yaxis();b.legend(fontsize=7);b.set_title("MCT 0413-4029 has not fully recovered",fontsize=10);b.set_ylabel("Magnitudes fainter")
R=pd.read_csv("saw.csv");R=R[(R.zr_p2p<.015)&(R.zg_p2p<.015)];h=R.TeffH>=35000;c.plot(R.rise[~h],R["drop"][~h],".",c=".7",ms=4,label="below 35,000 K");c.plot(R.rise[h],R["drop"][h],".",c="#c0392b",ms=6,label="35,000 K and hotter");c.plot([0,.12],[0,.12],"k:",lw=.8);c.set_xlim(-.003,.12);c.set_ylim(-.003,.12);c.set_xlabel("Largest sudden rise (mag)");c.set_ylabel("Largest sudden drop (mag)");c.legend(fontsize=7);c.set_title("1,246 quiet white dwarfs in ZTF",fontsize=10)
fig.savefig("figure.webp",dpi=100);pd.DataFrame(rows,columns=["star","survey","year","mag_fainter"]).round(4).to_csv("light_curves.csv",index=False)
