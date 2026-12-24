"""One table of brightness (magnitudes below normal, normal = Gaia G 15.18 in 2019) from every source -> epochs.csv"""
import os;os.chdir(os.path.dirname(os.path.abspath(__file__)))
import pandas as pd,numpy as np
P=pd.read_csv("plates_all_phot.csv");P=P[P.get("err").isna()] if "err" in P else P;K=[f"e{k}" for k in(0,5,10,15,20,25,30)];gr=np.array([0,.5,1,1.5,2,2.5,3])
P=P[P.e0>4*P.eflux]          # plate must reach the normal star at 4 sigma
P["series"]=P.plate.str.extract(r"([a-z]+)")
def stack(q,boot=400,seed=1):
    rng=np.random.default_rng(seed)
    def one(q):
        w=(q.e0/q.eflux)**2;w=np.minimum(w,np.median(w)*3);y=np.average(q.flux/q.e0,weights=w);c=np.array([np.average(q[k]/q.e0,weights=w) for k in K]);c=np.minimum.accumulate(c);x=np.interp(-y,-c,gr);
        if y>c[0]: x=-(y-c[0])/max(c[0]-c[1],.1)*.5
        return x
    v=one(q)
    if len(q)<2: return v,.35
    b=[one(q.iloc[rng.integers(0,len(q),len(q))]) for _ in range(boot)];return v,max(np.std(b),.12/np.sqrt(1),.3/np.sqrt(len(q)))
# empirical zero point per series from stars of the same colour is already in e0..e30; season bins
P["season"]=P.yr.astype(int);R=[]
for s in("a","b","mf"):
    for y,q in P[P.series==s].groupby("season"):
        for tag,qq in ([("",q)] if not(s=="a" and False) else []):
            v,e=stack(qq);R.append(dict(source=f"DASCH {s}",yr=qq.yr.mean(),fainter=v,err=e,n=len(qq),lo=qq.yr.min(),hi=qq.yr.max(),nbr=qq.nbr.median()))
T=pd.DataFrame(R)
L=[("UKST I plate",1979.42,-.06,.14,1),("UKST R plate",1997.32,.32,.09,1),("DENIS J",1999.26,.03,.09,1),("2MASS J",2000.15,.34,.04,1)]
D=pd.read_csv("decam.csv");D=D[(D.scatter<.1)];
for (y),q in D.groupby(D.yr.round(1)): L.append(("DECam r",q[q.band=="r"].yr.mean(),q[q.band=="r"].fainter.mean(),.03,int((q.band=="r").sum())))
W=pd.read_csv("wise_star.csv")
for r in W.itertuples(): L.append(("WISE W1 (starlight)",r.yr,-2.5*np.log10(max(r.fstar,.03)),1.0857*r.efs/max(r.fstar,.03),1))
S=pd.read_csv("sm.csv");S=S[S["filter"].isin(["r","i","z"])]
for y,q in S.groupby(S.year.round(1)): L.append(("SkyMapper",q.year.mean(),np.average(q.fainter,weights=1/(q.err**2+.0004)),max(.02,(1/(1/(q.err**2+.0004)).sum())**.5),len(q)))
g=pd.read_csv("gaia_ep.csv")
for y,q in g.groupby((g.t*10).round()/10): L.append(("Gaia G",q.t.mean(),q.g_mag.median()-15.18,.02,len(q)))
A=pd.read_csv("atlas_seasons.csv");A=A[(A.star=="target")&(A.F=="o")]
for r in A.itertuples(): L.append(("ATLAS o",r.yr,r.fainter,max(.05,1.0857*r.err/3860/10**(-.4*r.fainter)),r.n))
T=pd.concat([T,pd.DataFrame(L,columns=["source","yr","fainter","err","n"])]).sort_values("yr");T.to_csv("epochs.csv",index=False);pd.set_option("display.width",200);print(T.round(2).to_string())
