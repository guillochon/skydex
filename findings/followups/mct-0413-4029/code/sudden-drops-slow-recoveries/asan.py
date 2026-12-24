"""ASAS-SN g: seasonal level of MCT 0413-4029 and of blue and ordinary comparison stars. Per camera nightly medians; cameras joined through the nights they share; levels relative to 2017.5-2018.86."""
import pandas as pd,numpy as np,glob,os,warnings;warnings.simplefilter("ignore")
L=pd.read_csv("as/list.csv").set_index("n");X={}
def load(n):
    d=pd.read_csv(f"as/{n}.csv",comment="#");d=d[(d.quality==0)&(d.detected==1)&(d.flux_err>0)&(d.flux>0)];d["y"]=2000+(d.bjd-2451545)/365.25;d["n"]=np.floor(d.bjd-.3);d["m"]=-2.5*np.log10(d.flux);return d
D={n:load(n) for n in L.index if os.path.exists(f"as/{n}.csv")}
print(D["MCT"].groupby(["band","camera"]).agg(a=("y","min"),b=("y","max"),n=("y","size")).round(2).to_string())
def series(d,band="g",w=30.):
    d=d[d.band==band];d=d.assign(b=np.floor(d.n/w));T=d.groupby(["b","camera"]).m.agg(["median","size"]);T=T["median"].where(T["size"]>=8).unstack();T=T-T.median()
    for _ in range(30): T=T-T.sub(T.median(axis=1),axis=0).median()
    return T.mean(axis=1)
S=pd.DataFrame({n:series(d) for n,d in D.items()});S["y"]=2000+((S.index+.5)*30+.3-2451545)/365.25
W=[("2017.6-18.86",2017.6,2018.86),("2018.88-19.3",2018.88,2019.3),("2019.5-20.3",2019.5,2020.3),("2020.4-21.3",2020.4,2021.3),("2021.4-22.3",2021.4,2022.3),("2022.4-23.3",2022.4,2023.3),("2023.4-24.3",2023.4,2024.3),("2024.4-25.3",2024.4,2025.3),("2025.4-26.3",2025.4,2026.3),("2026.4-27",2026.4,2027)]
c=[x for x in S if x!="y"];T=pd.DataFrame({k:S[(S.y>=a)&(S.y<b)][c].median() for k,a,b in W});T=T.sub(T.iloc[:,0],axis=0);T["G"]=L.G;T["T"]=L["T"];print(T.round(3).to_string())
for lab in("blue","field"): 
    q=T[T.index.str.startswith(lab)].iloc[:,:-2];print(lab,"median",q.median().round(3).tolist(),"scatter",(1.4826*(q-q.median()).abs().median()).round(3).tolist());print("   MCT minus",(T.loc["MCT"].iloc[:-2]-q.median()).round(3).tolist())
S.to_csv("asassn_monthly.csv")
