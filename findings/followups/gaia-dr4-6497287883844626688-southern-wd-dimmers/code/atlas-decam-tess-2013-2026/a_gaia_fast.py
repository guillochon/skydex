"""Star A, Gaia epochs: changes between transits < 12 h apart, inside and outside the active span; and the level in 2019. -> a_gaia_fast.json"""
import json,numpy as np,pandas as pd
g=pd.read_csv("gaiaep_A.csv").dropna(subset=["g_mag"]).sort_values("g_obs_time");t=(g.g_obs_time+55197).values;q=t<58127.5;y=(g.g_mag-g.g_mag[q].median()).values;e=1.0857/g.g_flux_over_error.values;fl=1.4826
s=np.sqrt(max(0,y[q].var(ddof=1)-np.median(e[q])**2));o=[]
for i in range(len(t)-1):
    for j in range(i+1,len(t)):
        h=24*(t[j]-t[i])
        if h>12: break
        o.append((t[i],h,y[i],y[j],y[j]-y[i],(y[j]-y[i])/np.sqrt(e[i]**2+e[j]**2+2*s**2)))
P=pd.DataFrame(o,columns="mjd hours first second change sigma".split());a=P.mjd>58240;print("extra scatter",round(s,4),"quiet pairs",(~a).sum(),"max",P[~a].sigma.abs().max().round(2),P[~a].change.abs().max().round(3));print(P[a].round(3).to_string())
w=lambda k:(round(float(np.average(y[k],weights=1/(e[k]**2+s**2))),4),round(float((1/(e[k]**2+s**2)).sum()**-.5),4),int(k.sum()))
out=dict(quiet_scatter=round(float(y[q].std()),4),quiet_pairs=int((~a).sum()),quiet_max_sigma=round(float(P[~a].sigma.abs().max()),2),quiet_max_change=round(float(P[~a].change.abs().max()),3),march_2019=w((t>58546)&(t<58557)),jun_nov_2019=w((t>58655)&(t<58800)),jun_nov_faintest_and_brightest=[round(float(y[(t>58655)&(t<58800)].max()),3),round(float(y[(t>58655)&(t<58800)].min()),3)])
k=np.argmin(abs(t-58623.89));print(g.iloc[[k,k+1]][["g_n_obs","g_flux","g_flux_error","g_mag","bp_mag","rp_mag","transit_acq_flags","transit_proc_flags","phot_ccd_proc_flags","xp_ccd_info_flags"]].T.to_string())
out["pairs_active"]=P[a&(P.sigma.abs()>3)].round(3).to_dict("records");print(out);json.dump(out,open("a_gaia_fast.json","w"),indent=1)
