"""Recompute the headline numbers from the tables in this folder (numpy, scipy)."""
import csv,json,os
import numpy as np
from scipy.optimize import least_squares
H=os.path.dirname(os.path.abspath(__file__))
def tab(f):
    R=list(csv.DictReader(open(os.path.join(H,f))));return {k:np.array([float(r[k] or "nan") for r in R]) for k in R[0]}
z=tab("spx_target_rel.csv");l=z["lam"];phot=z["f"]/z["r"]          # normal-star flux in uJy at each point
o=np.argsort(l);P=np.poly1d(np.polyfit(np.log(l),np.log(phot),6));ph=lambda x:np.exp(P(np.log(x)))
B=lambda x,T:1/(x**3*np.expm1(14387.77/(x*T)))
f=lambda p:(10**(-.4*p[0]*(l/.9)**-1.5)+p[2]*B(l,p[1]*1e3)/ph(l)/(B(4.6,p[1]*1e3)/ph(4.6))-z["r"])/np.hypot(z["er"],.02)
b=least_squares(f,[.1,.7,.5],bounds=([-.5,.25,-1],[2,2.5,5]),loss="soft_l1").x
print("SPHEREx dust: T=%.0f K, excess at 4.6 um %.2f of the normal star"%(b[1]*1e3,b[2]))
t=tab("tess_lc.csv")
for s in np.unique(t["sector"]):
    r=t["rel"][t["sector"]==s];print("TESS sector %d: scatter %.3f, deepest dip %.2f"%(s,r.std(),1-r.min()))
for s,v in json.load(open(os.path.join(H,"tess_loc.json"))).items(): print("  sector",s,"variability offset %.1f arcsec"%np.hypot(v[0],v[1]))
w=json.load(open(os.path.join(H,"unwise_epochs.json")))
for k in "12":
    y,q=np.array(w[k]["yr"]),np.array(w[k]["f"]);print("W"+k,"mean 2016.6-2024.4 / mean 2010-2015: %.3f"%(q[y>2016.6].mean()/q[y<2016].mean()))
