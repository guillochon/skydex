"""Recompute the main numbers from the committed tables (numpy only, ~20 s): target events, blank-position false events,
single-plate marks against deeper neighbours, eruption recovery and recurrence limits. Writes results.json."""
import csv,json,os,numpy as np
D=os.path.dirname(os.path.abspath(__file__))+'/'; rd=lambda n:list(csv.DictReader(open(D+n)))
P=rd('plates.csv'); T=np.array([float(r['mjd_mid']) for r in P]); X=np.array([float(r['target_over_threshold']) for r in P]); M=np.array([float(r['B90']) for r in P])
yr=lambda t:2000+(t-51544.5)/365.25; WIN=30.; FA,FB=1.2,4.
C=np.zeros((len(P),400))
for r in rd('controls.csv'): C[int(r['plate_row']),int(r['position'])]=float(r['over_threshold'])
def events(x):
    k=np.where(x>FA)[0]
    if not len(k): return []
    return [q for q in np.split(k,np.where(np.diff(T[k])>WIN)[0]+1) if len(q)>1 or x[q].max()>FB]
out=dict(usable_plates=len(P),nights=len(np.unique(np.floor(T))),first=yr(T[0]),last=yr(T[-1]),B90_pct_10_50_90=np.percentile(M,[10,50,90]).round(1).tolist(),plates_deeper_than={b:int((M>b).sum()) for b in (12,13,14,15)})
out['target_events']=[dict(first=round(yr(T[q[0]]),2),last=round(yr(T[q[-1]]),2),plates=len(q),max_ratio=float(X[q].max())) for q in events(X)]
n=np.array([len(events(C[:,j])) for j in range(400)]); fr=(C>1).mean(0); cl=fr<.02
out['controls']=dict(n=400,with_event=int((n>0).sum()),persistent=int((~cl).sum()),others=int(cl.sum()),others_with_event=int((n[cl]>0).sum()),others_mean_events=float(n[cl].mean()))
S=[]
for i in np.where((X>FA)&(abs(T-25730)>60))[0]:
    B=float(P[i]['B_equiv']); k=[j for j in np.where((abs(T-T[i])<=10)&(M>B+.5))[0] if j!=i]
    S.append(dict(plate=P[i]['plate'],year=round(yr(T[i]),2),ratio=round(X[i],2),B=B,deeper_within_10d=len(k),of_which_see_it=int((X[k]>1).sum())))
out['single_plate_marks']=S
Q=rd('recovery.csv'); g=np.arange(10,17,.5); p12=np.array([[int(r[f'p12_B{b}']) for b in g] for r in Q])/100; p40=np.array([[int(r[f'p40_B{b}']) for b in g] for r in Q])/100
TEM={'1929':([0,15.97,18.91,27.9],[10.3,13.7,14.2,14.6]),'2003':([.98,1.99,3,8.99,12.99,16.51,161.2],[10.24,10.66,10.99,12.99,13.71,13.99,18.27])}
rng=np.random.default_rng(1); y0,y1=1889.5,1989.75; DAT={}
def one(k,t0):
    a,b=TEM[k]; i=np.arange(np.searchsorted(T,t0+a[0]),np.searchsorted(T,t0+a[-1])); 
    if not len(i): return False
    m=np.interp(T[i]-t0,a,b); i=i[m<16.6]; m=m[m<16.6]; j=np.clip(np.round((m-10)*2).astype(int),0,len(g)-1); u=rng.random(len(i)); h=T[i][u<p12[i,j]]
    return bool((u<p40[i,j]).any() or (len(h)>1 and np.diff(h).min()<=WIN))
for k in TEM:
    y=np.sort(rng.uniform(y0,y1,12000)); d=np.array([one(k,51544.5+(v-2000)*365.25) for v in y]); DAT[k]=y,d; E=d.mean()*(y1-y0)
    out['recovery_'+k]=dict(fraction=float(d.mean()),effective_years=float(E),shortest_mean_interval_95=float(E/4.744),by_decade={int(q):round(float(d[(y>=q)&(y<q+10)].mean()),2) for q in range(1890,1990,10)})
# evenly spaced eruptions linking 1929.21 and 2003.77, each date blurred by 10% of the interval times sqrt(steps to the nearer known eruption)
def eff(k,yc,s):
    y,d=DAT[k]; return min(float((np.exp(-(y-yc)**2/2/s**2)*d).sum()/len(y)*(y1-y0)/np.sqrt(2*np.pi)/s),1)
out['regular']=[]
for m in range(1,11):
    L=(2003.77-1929.21)/m; row=dict(interval=round(L,1))
    for k in TEM:
        q=1.
        for j in range(-60,m):
            yc=1929.21+j*L
            if j==0 or yc<1880: continue
            q*=1-eff(k,yc,max(.1*L*np.sqrt(min(j,m-j) if j>0 else -j),.3))
        row['p_all_missed_'+k]=round(q,3)
    out['regular'].append(row)
json.dump(out,open(D+'results.json','w'),indent=1); print(json.dumps(out,indent=1))
