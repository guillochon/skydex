"""Season-to-season changes in ZTF r and g for the blind sample of hot white dwarfs: how often does one fade by 0.05-0.1 mag for months to years?
60-day medians; field/readout channels aligned on the bins they share; a fade is >=2 consecutive bins below the star's median."""
import json,glob,os,sys,numpy as np,pandas as pd,warnings;warnings.simplefilter("ignore")
def binned(J,f,w=60.):
    T={}
    for o,v in J.items():
        if v["meta"]["filter"]!=f: continue
        t=np.array([(q["mjd"],q["mag"]) for q in v["lc"] if q["magerr"]<.06])
        if len(t)<40: continue
        b=np.floor(t[:,0]/w);u,c=np.unique(b,return_counts=True);T[o]=pd.Series({k:np.median(t[b==k,1]) for k,n in zip(u,c) if n>=4})
    if not T: return None
    T=pd.DataFrame(T).sort_index();T=T-T.median()
    for _ in range(8): T=T-T.sub(T.median(axis=1),axis=0).median()
    m=T.median(axis=1);return pd.DataFrame(dict(y=2000+((m.index+.5)*w-51544.5)/365.25,m=m.values-np.median(m)))
def stats(b):
    m=b.m.values;q=np.minimum(m[:-1],m[1:]);return dict(n=len(b),sd=1.4826*np.median(abs(m)),rng=np.percentile(m,95)-np.percentile(m,5),deep=q.max(),when=b.y.values[q.argmax()],bright=np.maximum(m[:-1],m[1:]).min())
if __name__=="__main__":
    R=[]
    for p in glob.glob("zt/*.json"):
        try: J=json.load(open(p))
        except Exception: continue
        x=dict(source_id=int(os.path.basename(p)[:-5]))
        for f in("zr","zg"):
            b=binned(J,f)
            if b is None or len(b)<8: continue
            x.update({f+"_"+k:v for k,v in stats(b).items()})
        R.append(x)
    R=pd.DataFrame(R).merge(pd.read_csv("wdvar.csv")[["source_id","Gmag","TeffH","vf","amp","RA_ICRS","DE_ICRS"]],on="source_id");R.to_csv("ztf_sample.csv",index=False)
    k=R[R.zr_deep.notna()&R.zg_deep.notna()];print(len(R),len(k),k.zr_rng.describe().round(4).to_dict());k=k.assign(j=k[["zr_rng","zg_rng"]].min(axis=1)).sort_values("j",ascending=False);print(k.head(20).round(3).to_string());print([(c,int((k.j>c).sum())) for c in(.03,.05,.07,.1)])
