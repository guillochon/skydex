"""Small-aperture differential DECam photometry from NSC DR2 measurements against field stars -> out/decam_psf.csv"""
import pandas as pd,numpy as np
from astropy.time import Time;from astropy.coordinates import SkyCoord,EarthLocation
M=pd.read_csv('out/nsc_meas.csv');R=pd.read_csv('out/ref.csv');O=M.groupby('objectid')[['ra','dec']].median()
print([c for c in M.columns if 'mag' in c or 'flag' in c or 'fwhm' in c])
o=[]
for (x,q) in O.iterrows():
    d=np.hypot((R.ra-q.ra)*np.cos(np.radians(q.dec)),R.dec-q.dec)*3600
    if d.min()<.6:r=R.loc[d.idxmin()];n=(d<6).sum();o.append((x,r.g,r.r,r.i,n))
O=pd.DataFrame(o,columns='objectid g r i n'.split()).set_index('objectid');rows=[]
t0,nb='166844_4396','166844_4397';loc=EarthLocation.from_geodetic(-70.8066,-30.1691,2207)
for (e,b),d in M[M['filter'].isin(list('gri'))].groupby(['exposure','filter']):
    a=d[d.objectid==t0]
    if not len(a):continue
    a=a.iloc[0];s=d[~d.objectid.isin([t0,nb])].merge(O[O.n==1],left_on='objectid',right_index=True);s=s[(s['flags']==0)&s[b].between(16.5,20)&(s.g-s.i).between(-.2,2)]
    out=[]
    for m in('mag_aper1','mag_aper2'):
        z=s[b]-s[m];c=np.polyfit(s.g-s.i-.8,z,1) if len(s)>12 else [0,z.median()];z0=np.median(z);k=abs(z-z0)<.15;out+=[a[m]+np.median(z[k]),1.48*np.median(abs(z[k]-np.median(z[k]))),k.sum()]
    n=d[d.objectid==nb];tm=Time(a.mjd,format='mjd',scale='utc',location=loc);bt=(tm.tdb+tm.light_travel_time(SkyCoord(183.49266,-44.25691,unit='deg'))).mjd
    rows.append((b,a.mjd,bt,((bt-60000.09856)/.242309521)%1,out[1-1],np.hypot(a.magerr_aper1,out[1]/np.sqrt(max(out[2],1))),out[3],out[4],out[5],a.mag_auto,n.mag_auto.iloc[0] if len(n) else np.nan,a.fwhm,a['flags']))
D=pd.DataFrame(rows,columns='filter mjd bmjd phase mag err mag2 scat2 nref mag_auto nbr_auto fwhm flags'.split()).sort_values(['filter','phase']);D.to_csv('out/decam_psf_all.csv',index=False);print(D.round(3).to_string())
D[(D.nref>=8)&(D.fwhm<2)].to_csv('out/decam_psf.csv',index=False)
