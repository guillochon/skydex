"""Forced ZTF photometry -> normalised flux, BJD_TDB mid-exposure."""
import numpy as np,pandas as pd,warnings;warnings.simplefilter('ignore')
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
SID=4263267933419173376
A=pd.read_csv('phot_ztfim.csv');A['fld']=A.file.str.split('_').str[2];o=[]
for (b,fl),g in A.groupby(['band','fld']):
    s=g[(g.sid!=SID)&(g.g>14)&(g.g<17.5)&(g.flux>0)&(g.err/g.flux<.05)];M=s.assign(m=-2.5*np.log10(s.flux)).pivot_table(index='file',columns='sid',values='m');M=M.loc[:,M.notna().mean()>.7]
    if len(M)<4: continue
    z=pd.Series(0.,M.index)
    for _ in range(20): c=M.sub(z,axis=0).median();z=M.sub(c,axis=1).median(axis=1)
    sc=1.4826*M.sub(c,axis=1).sub(z,axis=0).abs().median(axis=1);t=g[g.sid==SID].set_index('file').join(z.rename('z')).join(sc.rename('sc'));t['f']=t.flux*10**(.4*t.z);t['e']=t.err*10**(.4*t.z);q=(t.fwhm<3)&(t.sc<.06)&(t.e/t.f.median()<.5);t=t[q];n=np.average(t.f,weights=1/(t.e**2+(.1*t.f.median())**2));t['f']/=n;t['e']/=n;o.append(t.reset_index())
    print(b,fl,len(M),'kept',len(t),'stars',M.shape[1],'scatter',sc.median().round(4),'med err',t.e.median().round(3),'std f',t.f.std().round(3))
T=pd.concat(o);L=EarthLocation.from_geodetic(-116.8650,33.3563,1712);tt=Time(T.mjd.values+T.exp.values/2/86400,format='mjd',scale='utc',location=L);c=SkyCoord(291.70128,-.5682,unit='deg');T['bjd']=(tt.tdb+tt.light_travel_time(c)).jd
T=T.sort_values('bjd');T[['bjd','band','fld','f','e','fwhm','sc','exp']].to_csv('ztf_new.csv',index=False);print(T.exp.value_counts().to_dict())
