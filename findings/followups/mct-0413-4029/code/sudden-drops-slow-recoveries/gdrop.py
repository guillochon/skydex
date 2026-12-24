"""Blind search for sudden drops in Gaia DR4 G of variable hot white dwarfs: largest positive jump between the medians of 2-4 visits before and after each gap (all within 0.7 yr), and the later recovery."""
import pandas as pd,numpy as np,glob,os
W=pd.read_csv("wdvar.csv").set_index("source_id")
def visits(d):
    d=d[(d.g_flux>0)&(d.g_flux_error/d.g_flux<.05)].sort_values("g_obs_time");i=(d.g_obs_time.diff()>1).cumsum();g=d.groupby(i);f=g.g_flux.mean();return pd.DataFrame(dict(y=2010+g.g_obs_time.mean()/365.25,m=-2.5*np.log10(f),s=(g.g_flux.std()/g.g_flux.mean()),n=g.size())).reset_index(drop=True)
def main():
    R=[]
    for p in glob.glob("ep/*.csv"):
        s=int(os.path.basename(p)[:-4]);v=visits(pd.read_csv(p))
        if len(v)<15: continue
        y,m=v.y.values,v.m.values;b=(-9,);r=(-9,)
        for k in range(2,len(y)-1):
            if y[k]-y[k-1]>.5: continue
            t=(y[k]+y[k-1])/2;a=m[(y<t)&(y>t-.7)][-4:];c=m[(y>t)&(y<t+.7)][:4]
            if len(a)<2 or len(c)<2: continue
            j=np.median(c)-np.median(a);full=min(c)-max(a)   # every visit on one side clear of every visit on the other
            if full>b[0]: b=(full,j,y[k-1],y[k])
            if -(max(c)-min(a))>r[0]: r=(-(max(c)-min(a)),-j,y[k-1],y[k])
        if len(b)<4: continue
        sc=1.4826*np.median(abs(np.diff(m)))/2**.5;R.append(dict(source_id=s,nv=len(v),clear=b[0],drop=b[1],a=b[2],b=b[3],rise_clear=r[0],rise=r[1] if len(r)>1 else 0,ra_=r[2] if len(r)>1 else 0,p2p=sc,within=v.s.median(),rng=np.percentile(m,95)-np.percentile(m,5)))
    R=pd.DataFrame(R).set_index("source_id").join(W[["Gmag","TeffH","vf","Pwd","amp","BPmag","RPmag","RA_ICRS","DE_ICRS"]]);R.to_csv("gdrop.csv");print(len(R));print(R[R.clear>.015].sort_values("drop",ascending=False).round(3).to_string());print("rises");print(R[R.rise_clear>.015].sort_values("rise",ascending=False)[["rise_clear","rise","ra_","TeffH","Gmag"]].round(3).to_string())
if __name__=='__main__': main()
