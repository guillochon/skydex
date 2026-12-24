"""epoch photometry of the wide-area look-alikes: are they periodic?"""
import pandas as pd,numpy as np,glob,requests,io,os
from concurrent.futures import ThreadPoolExecutor
from astropy.timeseries import LombScargle
D=pd.concat([pd.read_csv(f) for f in glob.glob('gaia/w_*.csv')]);print(len(D),'stars from',len(glob.glob('gaia/w_*.csv')),'cones')
def g(s):
    f=f'gaia/wep_{s}.csv'
    for i in range(3):
        if os.path.exists(f):return
        try:
            r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',ID=f'Gaia DR4 {s}',RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='csv'),timeout=80)
            if r.status_code==200 and len(r.content)>500:open(f,'wb').write(r.content)
        except Exception:pass
with ThreadPoolExecutor(5) as p:list(p.map(g,D.source_id))
for q in D.itertuples():
    f=f'gaia/wep_{q.source_id}.csv'
    if not os.path.exists(f):print(q.source_id,'no epochs');continue
    d=pd.read_csv(f).dropna(subset=['g_flux']);d=d[d.g_flux>0];fr=np.linspace(1,14,90000);t=d.g_obs_time.to_numpy();p=LombScargle(t,d.g_flux.to_numpy(),d.g_flux_error.to_numpy(),nterms=1).power(fr,method='fast',assume_regular_frequency=True);k=p.argmax();a=2*np.pi*fr[k]*t;M=np.column_stack([np.ones(len(t))]+[h(j*a) for j in(1,2,3) for h in(np.cos,np.sin)]);y=d.g_mag.to_numpy();c=np.linalg.lstsq(M,y,rcond=None)[0]
    print(q.source_id,'G %.2f BP-RP %.2f n=%d P %.3f h power %.2f rms after 3 harm %.3f R21 %.2f pm %.1f+-%.1f'%(q.phot_g_mean_mag,q.phot_bp_mean_mag-q.phot_rp_mean_mag,len(d),24/fr[k],p[k],(y-M@c).std(),np.hypot(c[3],c[4])/np.hypot(c[1],c[2]),np.hypot(q.pmra,q.pmdec),q.pmra_error),flush=True)
