"""Timing residuals of every block against one parabola, and the plate period search. Writes timings.csv and figure.png."""
from lib import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
W=P0*1440; gr=np.arange(0,W,4.); B=pickle.load(open("tab.pkl","rb")); z=np.load("best.npz"); a,b,q,_=z["p"]; mod=lambda u:a+b*u+q*u*u
half=[]; rows=[(n,r[0],r[1],r[2],r[3]) for n,s in (("ASAS-SN V",z["sv"]),("ASAS-SN g",z["sg"])) for r in s]
for k,n in (("A","ASAS-3 V"),("D","Harvard plates"),("P","Pan-STARRS1"),("S","SkyMapper")):
    for o in B[k]:
        # the two halves of the orbit look alike: take the timing nearest the parabola, record how much the other half is preferred
        d=(gr+o["ref"]-mod(o["u"])+W/2)%W-W/2; h=abs(d)<W/4; c=np.where(h,o["chi"],np.inf); i=c.argmin(); x=mod(o["u"])+d[i]
        half.append((n,o["u"],c[i])); e=max(2.,(c<c[i]+1).sum()*4/2); rows.append((n,o["u"],x,e,o["n"]))
t=pd.DataFrame(rows,columns="survey u oc_min err_min n".split()); t["year"]=t.u+2020; t["resid_min"]=t.oc_min-mod(t.u); t["other_half_preferred_by"]=[0.]*(len(t)-len(half))+[x[2] for x in half]; t=t.sort_values("year")
t[["survey","year","n","oc_min","err_min","resid_min","other_half_preferred_by"]].round(3).to_csv("timings.csv",index=False,lineterminator="\n"); print(t.round(1).to_string())
C={"Harvard plates":"#b45309","ASAS-3 V":"#2563eb","Pan-STARRS1":"#7c3aed","SkyMapper":"#0f766e","ASAS-SN V":"#111827","ASAS-SN g":"#6b7280"}
fig,ax=plt.subplots(3,1,figsize=(8,9),constrained_layout=True)
U=np.linspace(-96,7.5,400); ax[0].plot(U+2020,mod(U)/60,color="#dc2626",lw=1.2,label="one steady decrease")
for n,c in C.items():
    k=t[t.survey==n]; ax[0].plot(k.year,k.oc_min/60,"o",color=c,ms=5,label=n); [ax[1].errorbar(j.year,j.resid_min,j.err_min,fmt="o",color=c,ms=5,lw=1,mfc=m) for j,m in ((k[k.other_half_preferred_by==0],c),(k[k.other_half_preferred_by>0],"white"))]
ax[0].set(ylabel="Arrival time minus\nfixed clock (hours)",title="PM 1-23: one parabola links 1926 to 2026"); ax[0].legend(fontsize=8,frameon=False)
ax[1].axhline(0,color="#dc2626",lw=1); ax[1].set(ylabel="Residual (minutes)",xlabel="Year",ylim=(-420,420)); ax[1].text(1955,330,"open: the other half of the orbit fits slightly better",fontsize=8)
s=S(load(PF)); s.setup(P2,qs); ax[2].plot(P2,s.pw(s.m).max(0),color="#b45309",lw=1); ax[2].axvline(.631398,color="#6b7280",ls=":",lw=1.3); ax[2].axvline(.631877,color="#dc2626",ls="--",lw=1)
ax[2].text(.631392,41,"period today",ha="right",fontsize=8,color="#6b7280"); ax[2].text(.63193,41,"extrapolated to 1938",fontsize=8,color="#dc2626"); ax[2].axhline(32.5,color="#111827",lw=.8,ls="-."); ax[2].text(P2[2],33.3,"highest of 300 scrambled sets",fontsize=8)
ax[2].set(xlabel="Half-orbit period in the Harvard plates, 1926 to 1952 (days)",ylabel="Signal strength ($\\Delta\\chi^2$)",ylim=(0,50))
for x in ax: x.spines[["top","right"]].set_visible(False)
fig.savefig("figure.png",dpi=105)
