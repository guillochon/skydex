"""Would a repeat of the 2018 fade of star A have been seen? The 2018 profile (Gaia + SkyMapper, linear interpolation) is moved by dt and compared with Gaia, DECam, SkyMapper and ATLAS away from the event.
Excluded = the data prefer no fade by delta chi2 > 25 (error floor 3%). usage: recur.py -> recurrence.json"""
import json,numpy as np,pandas as pd
P=np.array([(58222.2,0),(58242.8,.38),(58244.4,.44),(58251.8,.66),(58257.7,.62),(58278.3,.161),(58321.7,.139),(58339.8,.099),(58394.9,.029),(58430.2,0)]);T0=58251.8
prof=lambda t:1-10**(-.4*np.interp(t,P[:,0],P[:,1],0,0))      # fractional loss
g=pd.read_csv("gaiaep_A.csv");t=g.g_obs_time+55197;q=(t<58127.5);m=g.g_mag[q].median();D=[pd.DataFrame(dict(t=t,rel=10**(-.4*(g.g_mag-m))-1,e=np.maximum(1/g.g_flux_over_error,.015),src="Gaia"))]
d=pd.read_csv("dc_star.csv");d=d[(d.k=="A")&d.band.isin(list("grizY"))&(d.e<.1)&(d.mjd<59000)];D.append(pd.DataFrame(dict(t=d.mjd,rel=10**(-.4*d.dm)-1,e=.921*d.e,src="DECam")))
s=pd.read_csv("sm_star.csv");s=s[(s.k=="A")&(s.exp>50)&s.band.isin(list("gri"))&(s.e<.15)];D.append(pd.DataFrame(dict(t=s.mjd,rel=10**(-.4*s.dm)-1,e=.921*s.e,src="SkyMapper")))
a=pd.read_csv("atlas_nights.csv");a=a[a["name"]=="A_star"];D.append(pd.DataFrame(dict(t=a.t,rel=a.rel,e=a.e,src="ATLAS")))
A=pd.concat(D).dropna();A=A[((A.t<58222)|(A.t>58440))&((A.t<58540)|(A.t>58660))].reset_index(drop=True);A["e"]=np.hypot(A.e,.03);A["w"]=1/A.e**2
def dchi(tp):   # + = data prefer no fade peaking at tp
    x=-prof(A.t.values-tp+T0);return float((((A.rel-x)**2-A.rel**2)*A.w).sum())
tp=np.arange(56200,61396,2.);X=np.array([dchi(u) for u in tp]);ex=X>25;out={}
for n,(a0,b0) in dict(DECam_Gaia_2014_2017=(56900,58100),gap_2020_2021=(58850,59600),ATLAS=(59607,61396)).items(): k=(tp>=a0)&(tp<=b0);out[n]=round(float(ex[k].mean()),3)
print("share of peak dates excluded",out);k=(tp>59640)&(tp<61350);r=tp[k][~ex[k]];print("ATLAS era allowed peaks:",r.tolist()[:60]);Ps=np.arange(100,1600,1.);sv=[]
for p in Ps:
    n=[j for j in range(-20,40) if j!=0 and 56900<T0+j*p<61390 and abs(T0+j*p-58598)>60]
    if not n or not any(dchi(T0+j*p)>25 for j in n): sv.append(p)
print("surviving recurrence periods 100-1600 d:",len(sv),sv[:200]);out["surviving_periods_d"]=sv;out["counts"]=A.src.value_counts().to_dict();print(out["counts"]);json.dump(out,open("recurrence.json","w"),indent=1)
