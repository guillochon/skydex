import pandas as pd,numpy as np
d=pd.read_csv("gaia.csv");x=(d.ra.values[:,None]-d.ra.values)*np.cos(np.radians(43.82))*3600;y=(d.dec.values[:,None]-d.dec.values)*3600
s=np.hypot(x,y);np.fill_diagonal(s,1e9);d["nn"]=s.min(1)
d["bright"]=[(((s[i]<25)*10**(-.4*(d.gmag.values-d.gmag.values[i]))).sum()) for i in range(len(d))]
c=d[(d.d>.5)&d.gmag.between(19.0,19.75)&(d.nn>12)&(d.bright<.3)&(d.vf!="VARIABLE")&(d.bp_rp<2.0)].sort_values("d").head(14)
T=[dict(name="star",ra=189.19559029,dec=43.82151447,g=19.42,bp_rp=.17)]
for k,(_,r) in enumerate(c.iterrows()): T.append(dict(name=f"comp{k:02d}",ra=r.ra,dec=r.dec,g=r.gmag,bp_rp=r.bp_rp))
n=d[d.source_id==1540632639118845952].iloc[0];cd=np.cos(np.radians(n.dec))
dx,dy=(189.19559029-n.ra)*cd*3600,(43.82151447-n.dec)*3600   # star relative to the G=16.15 neighbour
for k,(a,b) in enumerate([(-dx,-dy),(-dy,dx),(dy,-dx)]):
    ra,de=n.ra+a/3600/cd,n.dec+b/3600
    m=np.hypot((d.ra-ra)*cd*3600,(d.dec-de)*3600);print("ring",k,"nearest gaia",np.sort(m)[:3].round(1))
    T.append(dict(name=f"ring{k}",ra=ra,dec=de,g=np.nan,bp_rp=np.nan))
pd.DataFrame(T).to_csv("targets.csv",index=False);print(pd.DataFrame(T).to_string())
