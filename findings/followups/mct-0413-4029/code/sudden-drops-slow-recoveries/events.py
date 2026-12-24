"""For each sawtooth star in ZTF: step date (change point, g and r together), depth in g, r, i, g/r and i/r ratios of all slow changes, compared with dust, cooling and grey."""
import json,numpy as np,pandas as pd,os,warnings;warnings.simplefilter("ignore")
Y=lambda m:2000+(m-51544.5)/365.25
EV={"PG 1526+014":(4417843183603168640,[2022.33]),"Ton 1285":(3986794909951986432,[2020.6,2023.6]),"WD J0115+4014":(371910770169171200,[2019.35]),"WD J0617+3758":(955946028012712320,[2021.97,2025.43]),"WD J0321+6532":(491347046100647040,[2025.25]),"KUV 21168+7338":(2274129833990167680,[2018.53])}
def exp(s):
    P=[]
    for o,v in json.load(open(f"zt/{s}.json")).items():
        l=[(q["mjd"],q["mag"],q["magerr"]) for q in v["lc"] if q["magerr"]<.06]
        if len(l)>30: P.append(pd.DataFrame(l,columns=["t","m","e"]).assign(f=v["meta"]["filter"][1],o=o))
    d=pd.concat(P)
    for f,g in d.groupby("f"):   # put channels on one level through 30-day bins they share
        b=np.floor(g.t/30);T=g.groupby([b,"o"]).m.median().unstack();z=pd.Series(0.,index=T.columns);T=T-T.median()
        for _ in range(20): T=T-T.sub(T.median(axis=1),axis=0).median()
        off=(g.groupby([b,"o"]).m.median().unstack()-T).median();d.loc[d.f==f,"m"]=g.m-g.o.map(off)
    return d.sort_values("t")
def kap(l,R=3.1):   # CCM89 optical
    x=1/l-1.82;a=1+.104*x-.609*x**2+.701*x**3+1.137*x**4-1.718*x**5-.827*x**6+1.647*x**7-.505*x**8;b=1.952*x+2.908*x**2-3.989*x**3-7.985*x**4+11.102*x**5+5.491*x**6-10.805*x**7+3.347*x**8;return a+b/R
def dT(l,T): x=14388/l/T;return x*np.exp(x)/(np.exp(x)-1)
lam=dict(g=.472,r=.634,i=.788);O=[]
print("g/r expected: dust Rv3.1 %.2f, Rv5.5 %.2f, cooling at 50 kK %.2f, grey 1; i/r: %.2f %.2f %.2f"%(kap(.472)/kap(.634),kap(.472,5.5)/kap(.634,5.5),dT(.472,5e4)/dT(.634,5e4),kap(.788)/kap(.634),kap(.788,5.5)/kap(.634,5.5),dT(.788,5e4)/dT(.634,5e4)))
rng=np.random.default_rng(1)
for n,(s,E) in EV.items():
    if not os.path.exists(f"zt/{s}.json"): print("no",n);continue
    d=exp(s);d["y"]=Y(d.t)
    B={f:g.assign(b=np.floor(g.t/30)).groupby("b").m.agg(["median","size","std"]) for f,g in d.groupby("f")}
    r=dict(star=n)
    for f in("g","i"):
        if f in B and "r" in B:
            q=B["r"].join(B[f],rsuffix="_2");q=q[(q["size"]>=3)&(q["size_2"]>=3)].dropna()
            if len(q)<8: continue
            x,y=q["median"].values,q["median_2"].values;ex=np.hypot(.006,1.25*q["std"]/q["size"]**.5).median();ey=np.hypot(.006,1.25*q["std_2"]/q["size_2"]**.5).median()
            def dem(x,y): k=(ey/ex)**2;a,b,c=np.var(x),np.var(y),np.cov(x,y)[0,1];return (b-k*a+np.sqrt((b-k*a)**2+4*k*c*c))/2/c
            boot=[dem(x[i],y[i]) for i in rng.integers(0,len(x),(400,len(x)))];r[f+"/r"]=round(dem(x,y),3);r["e_"+f]=round(1.4826*np.median(abs(np.array(boot)-np.median(boot))),3);r["n_"+f]=len(q)
    for e in E:
        w=d[(d.y>e-.5)&(d.y<e+.5)&d.f.isin(["g","r"])].copy();c=[];t=np.sort(w.t.unique());sg=.02
        cand=[(a+b)/2 for a,b in zip(t,t[1:])];gap=[(a,b) for a,b in zip(t,t[1:])]
        for tc in cand:
            x2=0;ok=1
            for f,g in w.groupby("f"):
                u,v=g[g.t<tc].m,g[g.t>tc].m
                if len(u)<4 or len(v)<4: ok=0;break
                x2+=np.minimum(((u-u.median())/sg)**2,16).sum()+np.minimum(((v-v.median())/sg)**2,16).sum()
            c.append(x2 if ok else np.inf)
        c=np.array(c);i=c.argmin();k=np.where(c<c[i]*(1+9/len(w)))[0];lo,hi=gap[k[0]][0],gap[k[-1]][1]
        dep={f:round(g[(g.t>hi)&(g.t<hi+120)].m.median()-g[(g.t<lo)&(g.t>lo-120)].m.median(),3) for f,g in d.groupby("f")};O.append(dict(r,date_lo=round(Y(lo),3),date_hi=round(Y(hi),3),days=round(hi-lo,1),**{"d_"+k:v for k,v in dep.items()}))
O=pd.DataFrame(O);print(O.to_string());O.to_csv("events.csv",index=False)
q=O.drop_duplicates("star").dropna(subset=["g/r"]);w=1/(q.e_g**2+.03**2);print("mean g/r",(q["g/r"]*w).sum()/w.sum(),"+-",w.sum()**-.5,"scatter",q["g/r"].std())
