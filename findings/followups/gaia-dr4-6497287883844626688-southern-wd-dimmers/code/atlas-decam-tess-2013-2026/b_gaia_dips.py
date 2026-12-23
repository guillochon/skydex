"""Star B: length of each Gaia dip from the nearest normal transits, whether DECam/SkyMapper fall inside the active span, and whether one box period fits. -> b_dips.json"""
import json,numpy as np,pandas as pd
d=pd.read_csv("gaiaep_B.csv");n=pd.read_csv("gaiaep_Bn.csv");t=d.g_obs_time.values+55197;y=(d.g_mag-d.g_mag.median()).values;tn=n.g_obs_time.values+55197;yn=(n.g_mag-n.g_mag.median()).values;dip=y>.1;o=[]
for i in np.where(dip)[0]:
    a=np.where(~dip[:i])[0][-1];b=i+1+np.where(~dip[i+1:])[0][0];j=np.where(abs(tn-t[i])<.01)[0];o.append(dict(mjd=round(t[i],3),depth_mag=round(float(y[i]),3),loss_pct=round(100*(1-10**(-.4*y[i])),1),normal_before_h=round(24*(t[i]-t[a]),1),normal_after_h=round(24*(t[b]-t[i]),1),neighbour_change=round(float(yn[j[0]]),3) if len(j) else None));print(o[-1])
s=(t>=t[dip][0])&(t<=t[dip][-1]);print("active span",t[dip][0],t[dip][-1],"transits",s.sum(),"dips",dip.sum());
f=np.arange(.2,12,.0002);best=[]
for w in (.02,.04,.06,.1,.15,.2,.3):
    ph=(t[dip][:,None]*f)%1;ref=ph[0];x=((ph-ref+.5)%1)-.5;sp=x.max(0)-x.min(0);k=np.where(sp<w)[0]
    for q in k:
        lo,hi=x[:,q].min(),x[:,q].max();z=((t[s&~dip]*f[q]-ref[q]+.5)%1)-.5
        if not ((z>=lo)&(z<=hi)).any(): best.append((round(24/f[q],3),round(sp[q]*24/f[q],2)))
print("single-window periods consistent with all dips and normal transits in the span:",len(best),best[:12]);json.dump(dict(dips=o,n_active_transits=int(s.sum()),span=[float(t[dip][0]),float(t[dip][-1])],n_consistent_periods=len(best)),open("b_dips.json","w"),indent=1,default=float)
