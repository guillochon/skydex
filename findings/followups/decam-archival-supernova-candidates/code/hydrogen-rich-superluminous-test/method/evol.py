import sys; sys.path.insert(0,'scripts'); from bbfit import *; import pandas as pd,json
BAND['py']=(9620,800,1.35)
d=pd.read_csv('out/lightcurve.csv'); d=d[(d.season=='event')&(d.mjd<57100)]
W=[(56924,56925),(56930,56931),(56943,56948),(56963,56965),(56981,56983.),(56989,56993),(57002,57009),(57013,57018)]
O=[]
for z in (.353,.373,.391):
    print('z',z)
    for a,b in W:
        q=d[(d.mjd>a)&(d.mjd<b)&(~d.band.eq('GG'))]; 
        # common decline inside a window taken out with a linear trend per band only where a window is long: none here is above 8 days
        if q.band.str[-1].nunique()<2: continue
        r=fit([(x.band,x.flux_nmgy,x.err_nmgy) for x in q.itertuples()],z,sys_=.04); t=q.mjd.mean(); O.append(dict(z=z,mjd=t,**{k:(v if np.ndim(v)==0 else list(v)) for k,v in r.items()}))
        print(f"  {t:.1f} n{len(q)} T {r['T']:.0f} [{r['Tr'][0]:.0f},{r['Tr'][1]:.0f}] R {r['R']/1e15:.2f} [{r['Rr'][0]/1e15:.2f},{r['Rr'][1]/1e15:.2f}] L {r['L']/1e43:.1f} [{r['Lr'][0]/1e43:.1f},{r['Lr'][1]/1e43:.1f}] chi2 {r['chi2']:.1f}")
json.dump(O,open('out/bb.json','w'))
# expansion: R = v (t-t0)/(1+z)
for z in (.05,.1,.2,.353,.373,.391,.6):
    Q=[]
    for a,b in W[:7]:
        q=d[(d.mjd>a)&(d.mjd<b)&(~d.band.eq('GG'))]
        if q.band.str[-1].nunique()<2: continue
        r=fit([(x.band,x.flux_nmgy,x.err_nmgy) for x in q.itertuples()],z,sys_=.04,n=80); Q.append((q.mjd.mean(),r['R'],np.diff(r['Rr'])[0]/2))
    Q=np.array(Q); 
    v=(Q[1,1]-Q[0,1])/((Q[1,0]-Q[0,0])/(1+z)*86400)/1e5; ve=np.hypot(Q[0,2],Q[1,2])/((Q[1,0]-Q[0,0])/(1+z)*86400)/1e5
    w=1/np.hypot(Q[:,2],.05*Q[:,1]); k=Q[:,0]<56999; A=np.c_[(Q[k,0]-56924)/(1+z)*86400,np.ones(k.sum())]; c,cv=np.linalg.lstsq(A*w[k][:,None],Q[k,1]*w[k],rcond=None)[0],np.linalg.inv((A*w[k][:,None]).T@(A*w[k][:,None]))
    print('z',z,'v first pair',round(v),'+-',round(ve),'| line to Nov 30: v',round(c[0]/1e5),'+-',round(cv[0,0]**.5/1e5),'km/s, R=0 at MJD',round(56924-c[1]/c[0]/86400*(1+z),1))
