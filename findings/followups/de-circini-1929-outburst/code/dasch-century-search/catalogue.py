"""Photographic-B estimate for every Gaia star: G plus a cubic in BP-RP, fitted to APASS B."""
import numpy as np
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
t=Table.read('gaia/field.ecsv'); r=Table.read('refcat.ecsv')
F=lambda c:np.asarray(t[c].filled(np.nan) if hasattr(t[c],'filled') else t[c],float)
G,x=F('g'),F('bp')-F('rp'); print('no colour',np.isnan(x).sum())
c=SkyCoord(F('ra'),F('dec'),unit='deg'); p=r['pos']; m=np.asarray(r['stdmag'].filled(np.nan),float)
i,d,_=p.match_to_catalog_sky(c); k=(d.arcsec<1.0)&np.isfinite(m)&np.isfinite(x[i])&(m<16)
X=x[i][k];Y=m[k]-G[i][k]; ok=np.ones(k.sum(),bool)
for _ in range(8):
    q=np.polyfit(X[ok],Y[ok],3); z=Y-np.polyval(q,X); ok=abs(z)<3*1.48*np.median(abs(z[ok]))
print('B-G poly',q,'rms',z[ok].std(),ok.sum(),len(ok),X.min(),X.max())
B=G+np.polyval(q,np.clip(np.nan_to_num(x,nan=1.2),X.min(),3.5)); t['B']=B
t.write('gaia/fieldB.ecsv',overwrite=True)
