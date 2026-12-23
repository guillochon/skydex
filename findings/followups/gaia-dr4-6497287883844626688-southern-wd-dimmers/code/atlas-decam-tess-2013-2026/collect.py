"""Numbers quoted in the follow-up, read from the result files. -> summary.json"""
import json,numpy as np,pandas as pd
J=lambda f:json.load(open(f+".json"));S={};R=J("atlas_results");I=pd.read_csv("atlas_injections.csv").set_index(["star","depth","days"]).recovered_any_time;s=pd.read_csv("sm_star.csv");d=pd.read_csv("dc_star.csv");g=pd.read_csv("epochs_A.csv");iso=lambda m:pd.to_datetime(m+2400000.5,unit="D",origin="julian").strftime("%Y-%m-%d")
A=s[(s.k=="A")&(s.exp>50)&(s.mjd>58240)&(s.mjd<58260)];n=[]
for t,q in A.groupby("date"): n.append({"date":t,**{b:[round(float(np.average(h.dm,weights=h.e**-2)),3),round(float((h.e**-2).sum()**-.5),3)] for b,h in q.groupby("band")}})
c=[(v["g"][0]-v["r"][0],np.hypot(v["g"][1],v["r"][1])) for v in n if "g" in v and "r" in v];w=np.array([1/e**2 for _,e in c])
S["A_skymapper_may2018"]=dict(nights=n,g_minus_r_change=[round(float(np.average([x for x,_ in c],weights=w)),3),round(float(w.sum()**-.5),3)],comparison_medians=[round(float(A.cmed.min()),3),round(float(A.cmed.max()),3)],faintest_comparison=round(float(A.cmax.max()),3))
G=g[g.survey=="Gaia"];lo,hi,first,lastf=58222.177,58242.770,58242.770,58420.889
S["A_dates"]=dict(last_normal=[lo,iso(lo),G.loc[(G.mjd-lo).abs().idxmin(),["fainter_mag","err"]].tolist()],first_faint=[first,iso(first)],onset_within_days=round(hi-lo,1),last_faint_gaia=[lastf,iso(lastf),G.loc[(G.mjd-lastf).abs().idxmin(),["fainter_mag","err"]].tolist()],normal_decam=[58430.160,iso(58430.16)],min_days=round(lastf-first,0),max_days=round(58430.16-lo,0))
q=d[(d.k=="A")&(d.mjd>58127)&(d.mjd<59400)];S["A_decam_after"]=q[["date","mjd","band","dm","e","cmed","cmax","nc"]].round(3).to_dict("records")
b=d[(d.k=="A")&(d.mjd<58127.5)&(d.e<.1)&d.band.isin(list("griz"))];S["A_decam_quiet"]=dict(frames=len(b),first=b.date.min(),last=b.date.max(),max_abs_change=round(float(b.dm.abs().max()),3),scatter=round(float(b.dm.std()),3))
S["A_gaia_fast_and_2019"]=J("a_gaia_fast");S["A_recurrence"]=J("recurrence")
for k in "AC":
    v=R[k+"_star"];o=[x for x in R if x[0]==k and "star" not in x];S[k+"_atlas"]=dict(nights=v["nights"],first=iso(v["mjd"][0]),last=iso(v["mjd"][1]),deepest=v["deepest"],by_year=v["by_year"],controls={x:R[x]["deepest"] for x in o})
S["A_atlas_recovered"]={f"{int(100*a)}% {t}d":round(float(x),3) for (_,a,t),x in I.loc[["A"]].items()}
S["B_atlas_controls"]={x:R[x]["deepest"] for x in R if x[0]=="B"};S["B_gaia_dips"]=J("b_dips");T=J("tess_limits");U=J("tess_inject_raw");S["tess"]={k:dict(days=v["days"],sectors=v["sectors"],**{h:dict(deepest=v[h]["deepest"][0],highest=v[h]["highest"]) for h in ("1h","2h","4h")}) for k,v in T.items()};S["tess_injections_recovered"]={k:v[0] for k,v in U.items()}
B=d[(d.k=="B")&(d.mjd>58341)&(d.mjd<58446)];S["B_decam_in_active_span"]=B[["date","band","dm","e"]].round(3).to_dict("records")
S["C_seasons_atlas_pct"]=J("c_slow");S["C_detrended_atlas"]=J("c_detrended");S["C_gaia_period"]=J("c_gaia_period");S["C_colour"]=J("c_colour");t=pd.read_csv("atlas_60d.csv");t=t[(t.name=="C_star")&(t.err<4)];S["C_atlas_60d_range_pct"]=[t.pct.min(),t.pct.max()];S["plates"]=J("plates")
json.dump(S,open("summary.json","w"),indent=1,default=float);print(len(json.dumps(S)))
