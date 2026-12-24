"""Occulted-starlight + constant-dust decomposition of G, W1, W2; SED; near-IR epochs relative to Gaia"""
import numpy as np,pandas as pd
ep=pd.read_csv("gaia_ep.csv");o=pd.read_csv("wise_epochs.csv");FG=lambda m:10**(-.4*(m-15.18))
t=ep.t.values;g=ep.g_mag.values
R={}
for b,sy in((1,250),(2,450)):
    d=o[o.band==b].copy();fr=[];ok=[]
    for y in d.yr:
        k=abs(t-y)<.12
        if not k.any(): k=np.argsort(abs(t-y))[:2] if abs(t-y).min()<.2 else k
        fr.append(np.mean(FG(g[k])) if np.any(k) else np.nan)
    d["fr"]=fr;x=d.dropna(subset=["fr"]);s=np.hypot(x.eflux,np.hypot(sy,.02*x.flux));A=np.c_[np.ones(len(x)),x.fr];W=1/s.values;C=np.linalg.inv((A*W[:,None]).T@(A*W[:,None]));p=C@((A*W[:,None]).T@(x.flux.values*W));r=(x.flux-A@p)*W
    print("W",b,"dust %.0f±%.0f star %.0f±%.0f"%(p[0],C[0,0]**.5,p[1],C[1,1]**.5),"chi2",(r**2).sum().round(1),len(x)-2,"star mag",22.5-2.5*np.log10(p[1]),"dust mag",22.5-2.5*np.log10(p[0]));R[b]=p,C;d["fstar"]=(d.flux-p[0])/p[1];d["efs"]=np.hypot(d.eflux,np.hypot(sy,.02*d.flux))/p[1];d.to_csv("wise_star.csv" if b==1 else "wise_star2.csv",index=False);print(d[["yr","flux","fr","fstar","efs"]].round(3).to_string())
r=R[1][0][1]/R[2][0][1];print("star W1-W2",-2.5*np.log10(r)," err ",1.0857*np.hypot(R[1][1][1,1]**.5/R[1][0][1],R[2][1][1,1]**.5/R[2][0][1]))
