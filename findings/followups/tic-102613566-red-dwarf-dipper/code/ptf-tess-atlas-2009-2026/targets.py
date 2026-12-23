"""Pick ATLAS targets: the star, comparison stars of similar brightness and colour, and ring positions around the bright neighbour."""
import pandas as pd,numpy as np
d=pd.read_csv("gaia_esa.txt");cd=np.cos(np.radians(67.98155));X=(d.ra-61.534262).values*cd*3600;Y=(d.dec-67.98155).values*3600
d["d"]=np.hypot(X,Y);s=np.hypot(X[:,None]-X,Y[:,None]-Y);np.fill_diagonal(s,1e9);d["nn"]=s.min(1)
fl=10**(-.4*d.g.values);d["cont"]=[(fl[s[i]<12].sum())/fl[i] for i in range(len(d))]
bri=d.g.values<13.5;d["dbright"]=np.where(bri[None,:],s,1e9).min(1)
d["x"]=X;d["y"]=Y;print(len(d));print(d[d.d<75].sort_values("d")[["source_id","ra","dec","x","y","d","g","bp_rp","plx","eplx","pmra","pmdec","ruwe","vf","rv","erv"]].round(3).to_string())
c=d[(d.d>5)&d.g.between(16.9,17.8)&(d.bp_rp>1.8)&(d.cont<.08)&(d.ruwe<1.4)&(d.dbright>30)].copy()
c["score"]=abs(c.g-17.42)+.5*abs(c.bp_rp-2.77);c=c.sort_values("score");print(len(c));print(c.head(30)[["ra","dec","d","g","bp_rp","cont","dbright","vf"]].round(3).to_string())
# ---- choose
T=[dict(name="star",ra=61.534262,dec=67.98155,g=17.378,bp_rp=2.80,note="target")]
for k,(_,r) in enumerate(c.head(8).iterrows()):T.append(dict(name=f"comp{k:02d}",ra=r.ra,dec=r.dec,g=r.g,bp_rp=r.bp_rp,note="similar brightness and colour"))
br=np.where((d.g.values>9.8)&(d.g.values<11.8))[0];e=[]
for j in br:
    for i in np.where((s[j]>28)&(s[j]<42)&(d.g.values>16.4)&(d.g.values<18.4)&(d["cont"].values<.15)&(d.d.values>5))[0]:e.append((abs(s[j][i]-34.8)/7+abs(d.g[i]-17.4)+abs(d.g[j]-10.8),i,j))
for q,i,j in sorted(e)[:8]:print("near-bright",round(q,2),d.ra[i].round(5),d.dec[i].round(5),"G",d.g[i],"col",d.bp_rp[i],"sep",s[j][i].round(1),"bright G",d.g[j])
for k,(q,i,j) in enumerate(sorted(e)[:3]):T.append(dict(name=f"near{k}",ra=d.ra[i],dec=d.dec[i],g=d.g[i],bp_rp=d.bp_rp[i],note=f"{s[j][i]:.0f} arcsec from a G={d.g[j]:.1f} star"))
n=d[d.source_id==490716544900592640].iloc[0]
import itertools
o=[]
for a in range(0,360,5):
    if a<40 or a>320:continue
    x=n.x+34.84*np.sin(np.radians(a));y=n.y+34.84*np.cos(np.radians(a));m=np.hypot(X-x,Y-y);k=m<25;o.append((sum(fl[k]*np.exp(-m[k]**2/2/3.**2))*10**(.4*17.4),a,x,y,m[(d.g<19)].min()))
o.sort();pk=[]
for q in o:
    if all(min(abs(q[1]-p[1]),360-abs(q[1]-p[1]))>=60 for p in pk):pk.append(q)
for k,q in enumerate(pk[:3]):print("ring PA",q[1],"nearest G<19 star",round(q[4],1));T.append(dict(name=f"ring{k}",ra=61.534262+q[2]/3600/cd,dec=67.98155+q[3]/3600,g=np.nan,bp_rp=np.nan,note=f"empty sky, 34.8 arcsec from the G=10.8 neighbour, PA {q[1]}"))
pd.DataFrame(T).to_csv("targets.csv",index=False);print(pd.DataFrame(T).to_string())
