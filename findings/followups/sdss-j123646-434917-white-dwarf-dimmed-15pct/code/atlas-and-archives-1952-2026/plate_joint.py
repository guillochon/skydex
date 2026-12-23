"""Joint test of the 1952-08-22 POSS-I plates O115 and E115 against other white dwarfs on the same two plates.
S/N at the nominal place (shifted by the plate's median offset) as a function of G and BP-RP; the target's S/N then gives a fade on each plate, with the leave-one-out scatter of the white dwarfs as error."""
import numpy as np,pandas as pd
SID=1540632634823343232;T=pd.read_csv("wdphot.csv");N=pd.read_csv("gaia_pm.csv")
rng=np.random.default_rng(1)
for s,pl in (("blue","O115"),("red","E115")):
    t=T[(T.surv==s)&(T.plate==pl)].copy();x=t[t.sid==SID].iloc[0];w=t[t.sid!=SID]
    f0=lambda t:t.snrmax*t.noise/t.noise.median();t["F"]=f0(t);x=t[t.sid==SID].iloc[0];w=t[t.sid!=SID].copy()
    # sequence F(G,c) = A 10^(-0.4 k (G-19.4)) (1+b c), robust fit in flux
    from scipy.optimize import least_squares
    mod=lambda p,g,c:p[0]*10**(-.4*p[1]*(g-19.4))*10**(-.4*p[2]*c)
    fit=lambda q:least_squares(lambda p:np.arcsinh(mod(p,q.g,q.c)/2)-np.arcsinh(q.F/2),[8,1,0],loss="soft_l1",f_scale=.15).x
    p=fit(w);res=np.arcsinh(w.F/2)-np.arcsinh(mod(p,w.g,w.c)/2);k=abs(res)<1.0;print(pl,"WDs",len(w),"blends/outliers dropped",(~k).sum(),"params",p.round(2));w=w[k];p=fit(w)
    e=mod(p,x.g,x.c);loo=[]
    for i in w.index: q=w.drop(i);pp=fit(q);v=w.loc[i];g=np.linspace(-3,4,1401);loo.append((v.g,v.F/mod(pp,v.g,v.c)))
    loo=np.array(loo);n=abs(loo[:,0]-19.4)<.45;print("  target S/N %.1f, expected %.1f; ratio %.2f"%(x.F,e,x.F/e),"| ratios of WDs within 0.45 mag n=%d: 16/50/84 pct %s; min %.2f; fraction <= target %.3f"%(n.sum(),np.percentile(loo[n,1],[16,50,84]).round(2),loo[n,1].min(),(loo[n,1]<=x.F/e).mean()))
    for D in (0,.2,.3,.4,.5,.6,.8,1.):
        g0=x.g+D;e=mod(p,g0,x.c);near=w[abs(w.g-g0)<.4];r=near.F/mod(p,near.g,near.c);sd=max(1.4826*np.median(abs(r-1)),.0);print("    fade %.1f: expect S/N %.1f +- %.1f (n=%d), target is %+.1f sigma, frac of WDs this low %.2f"%(D,e,sd*e,len(near),(x.F-e)/np.hypot(sd*e,.6),(r*e<=x.F).mean()))
    a=T[(T.surv==s)&(T.plate==pl)&(T.sid!=SID)].copy();a["F"]=f0(a);a["ratio"]=a.F/mod(p,a.g,a.c);print("  all WDs incl. dropped, lowest ratios:",[(round(v.g,2),round(v.c,2),round(v.F,1),round(v.ratio,2)) for v in a.sort_values("ratio").head(4).itertuples()],"dropped:",[(round(v.g,2),round(v.F,1),round(v.ratio,2)) for v in a.itertuples() if v.Index not in w.index])
