"""ATLAS positions: each star, isolated comparison stars of similar G, and blank positions as far from the bright neighbour as the star is. -> targets.csv"""
import pandas as pd,numpy as np
from getgaia import S
NC=dict(A=8,C=6,B=5);NB=dict(A=6497287888140606080,C=6570506257221167104,B=6447828831467402880);T=[]
for k,(ra,de) in S.items():
    d=pd.read_csv(f"gaia_{k}.csv");cd=np.cos(np.radians(de));x,y=(d.ra-ra).values*cd*3600,(d.dec-de).values*3600;g=d.g.fillna(21).values
    st=d.iloc[0];T.append(dict(name=k+"_star",ra=ra,dec=de,g=st.g,bp_rp=st.bp-st.rp))
    s=np.hypot(x[:,None]-x,y[:,None]-y);np.fill_diagonal(s,1e9)
    d["nn"]=s.min(1);d["cont"]=[(10**(-.4*(g-g[i])))[s[i]<25].sum() for i in range(len(d))]
    c=d[(d.sep>40)&(d.g.between(st.g-.25,st.g+.35))&(d.cont<(.3 if k!="B" else .6))&(d.nn>(8 if k!="B" else 6))&(d.vf!="VARIABLE")&(d.ruwe<1.3)&(d.bp-d.rp<1.6)].head(NC[k])
    for j,(_,r) in enumerate(c.iterrows()): T.append(dict(name=f"{k}_comp{j}",ra=r.ra,dec=r.dec,g=r.g,bp_rp=r.bp-r.rp))
    n=d[d.source_id==NB[k]].iloc[0];dx,dy=(ra-n.ra)*cd*3600,(de-n.dec)*3600
    for j,(a,b) in enumerate([(-dx,-dy),(-dy,dx),(dy,-dx)]):
        r,e=n.ra+a/3600/cd,n.dec+b/3600;m=np.hypot((d.ra-r)*cd*3600,(d.dec-e)*3600);o=np.argsort(m)[:3]
        print(k,"ring",j,[(round(m[i],1),round(g[i],1)) for i in o])
        if j<2 or k=="B": T.append(dict(name=f"{k}_ring{j}",ra=r,dec=e))
T=pd.DataFrame(T);T.to_csv("targets.csv",index=False);print(T.round(3).to_string())
