"""Pan-STARRS: calibrate forced photometry with field stars, compare with catalogue detections, write ps1_epochs.csv (BJD_TDB)."""
import numpy as np,pandas as pd,warnings;warnings.simplefilter('ignore')
SID=4263267933419173376
A=pd.read_csv('phot_warps.csv');A=A[(A.flux>0)];o=[]
for b,g in A.groupby('band'):
    s=g[(g.sid!=SID)&(g.g>14.8)&(g.g<18)&(g.err/g.flux<.05)&(g['cov']>.95)];M=s.assign(m=-2.5*np.log10(s.flux)).pivot_table(index='file',columns='sid',values='m')
    M=M.loc[:,M.notna().sum()>=max(3,.4*len(M))];z=pd.Series(0.,M.index)
    for _ in range(20):
        c=(M.sub(z,axis=0)).median();r=M.sub(c,axis=1);z=r.median(axis=1)
    R=M.sub(c,axis=1).sub(z,axis=0);sc=1.4826*(R.sub(R.median(axis=1),axis=0)).abs().median(axis=1)
    t=g[g.sid==SID].set_index('file');t=t.join(z.rename('z')).join(sc.rename('sc'));t['m']=-2.5*np.log10(t.flux)-t.z;t['e']=1.0857*t.err/t.flux;o.append(t.reset_index())
    print(b,'files',len(M),'stars',M.shape[1],'typical scatter',sc.median().round(4))
T=pd.concat(o)
d=pd.read_csv('raw_ps1det.txt');d['r']=np.hypot((d.ra-291.701279),(d.dec+.5682))*3600;d=d[d.r<1.2];d['mag']=-2.5*np.log10(d.psfFlux/3631);d['b']=d.filterID.map(dict(enumerate('0grizy')));d['em']=1.0857*d.psfFluxErr/d.psfFlux
T['t']=T.mjd+T.exp/2/86400
T['cat']=np.nan
for i in T.index:pass
T=T.reset_index(drop=True)
for i,r in T.iterrows():
    q=d[(d.b==r.band)&(abs(d.obsTime-r.t)<5e-5)]
    if len(q): T.loc[i,'cat']=q.mag.iloc[0]
for b,g in T.groupby('band'):
    k=(g.m-g['cat']).median();T.loc[g.index,'m']-=k;print(b,'zp',k,'resid sd',(g.m-k-g['cat']).std())
used=d[[not any(abs(T.t-x)<5e-5) for x in d.obsTime]];print('catalogue only:',len(used))
T['src']='warp';U=pd.DataFrame(dict(t=used.obsTime,band=used.b,m=used.mag,e=used.em,exp=used.expTime,src='cat',sc=0,q=used.psfQfPerfect))
T=pd.concat([T[['t','band','m','e','exp','src','sc','fwhm','cat','cov']],U]).sort_values('t')
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
import astropy.units as u
L=EarthLocation.from_geodetic(-156.2559,20.7071,3055)
c=SkyCoord(291.70128,-.5682,unit='deg')
for sc in ('tai','utc'):
    tt=Time(T.t.values,format='mjd',scale=sc,location=L);T['bjd_'+sc]=(tt.tdb+tt.light_travel_time(c)).jd
T.to_csv('ps1_epochs.csv',index=False);print(T.drop(columns=['bjd_utc']).to_string())
