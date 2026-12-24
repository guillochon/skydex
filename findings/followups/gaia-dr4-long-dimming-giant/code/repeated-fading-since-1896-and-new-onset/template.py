"""Slide the 1896-2000 record along the 2010-2024 light curve by whole numbers of periods; plus simple occultation geometry."""
import os;os.chdir(os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd
T=pd.read_csv("seasons.csv");new=T[T.yr>2009];old=T[T.yr<2009]
g=np.arange(2010.17,2026.75,.1);y=[]
for x in g: w=np.exp(-.5*((new.yr-x)/.15)**2)/new.err.clip(.05)**2+1e-9*np.exp(-abs(new.yr-x)/.3);y.append(np.average(new.fainter,weights=w))
y=np.array(y);res=[]
for P in np.arange(15,45,.1):
    c=n=0;d=[]
    for r in old.itertuples():
        k=np.round((2018.5-r.yr)/P);x=min((r.yr+j*P for j in(k-1,k,k+1)),key=lambda v:abs(v-2018.5))
        if g[0]<=x<=g[-1]: dd=(min(r.fainter,2.5)-min(np.interp(x,g,y),2.5));c+=dd**2/(r.err**2+.3**2);n+=1;d.append((round(r.yr,1),round(x,1),round(dd,2)))
    res.append((P,c,n,c/max(n,1),d))
R=pd.DataFrame(res,columns=["P","chi2","n","per","d"]);R=R[R.n>=8];print(R.sort_values("per")[["P","chi2","n","per"]].head(14).round(2).to_string());print(R[R.P.between(21,24)][["P","chi2","n","per"]].iloc[::2].round(2).to_string())
b=R.sort_values("per").iloc[0];print(b.d)
i=(abs(R.P-22.4)).idxmin();print(R.loc[i].d)
AU=1.496e8;Rs=6.957e5
for M in(1.2,2.0,3.0): print("M",M,"a",round((M*22.4**2)**(1/3),2),"AU  rel. speed",round(29.78*(M/22.4)**(1/3),1),"km/s")
for q in(.3,.4,.5,1): print("disc radius/a",q,"longest faint spell",round(np.arcsin(q)/np.pi*22.4,1),"yr")
print("onset speed if sharp edge: >",round(.6*20*Rs/((1936.21-1935.55)*3.156e7),2),"km/s")

f=0
for e in np.arange(0,.95,.05):
    M=np.linspace(0,2*np.pi,20001);E=M.copy()
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x=np.cos(E)-e;y=np.sqrt(1-e*e)*np.sin(E);R=.4*(1-e);f=max(f,((abs(y)<R)&(x<0)).mean())
print("eccentric orbit, apastron in front, disc radius 0.4 x periastron: longest faint spell",round(f*22.4,1),"yr")
