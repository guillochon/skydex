import requests,pandas as pd,numpy as np,io,os
Q="select source_id,phot_g_mean_mag as g,bp_rp,parallax,parallax_error,ruwe,mh_gspphot as mh,teff_gspphot as teff,logg_gspphot as logg,ra,dec,pmra,pmdec from gaiadr3.gaia_source where parallax>8 and parallax_over_error>60 and bp_rp between 0.95 and 1.07 and ruwe<1.15 and phot_g_mean_mag<13"
if not os.path.exists('local.csv'):
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=Q),timeout=100);print(r.status_code,len(r.content));open('local.csv','wb').write(r.content)
d=pd.read_csv('local.csv');d['M']=d.g+5*np.log10(d.parallax)-10;print(len(d),d.mh.describe().round(2).to_dict())
d=d[d.M.between(4.2,7.5)]
# slope of the sequence with colour, then move every star to the target's intrinsic colour
C0=1.0149-.015;p=np.polyfit(d.bp_rp-C0,d.M,1);
for _ in range(5):r=d.M-np.polyval(p,d.bp_rp-C0);k=abs(r-r.median())<.4;p=np.polyfit(d.bp_rp[k]-C0,d.M[k],1)
d['M0']=d.M-p[0]*(d.bp_rp-C0);print('slope',p.round(2));f=lambda x:np.percentile(x,[2.5,16,50,84,97.5]).round(2)
print('all',len(d),f(d.M0));h,b=np.histogram(d.M0,np.arange(5,7,.05));print('mode',b[h.argmax()]+.025)
for a,b in((-.75,-.45),(-.45,-.25),(-.25,-.1),(-.24,.02),(-.1,.05),(.05,.3)):
    q=d[d.mh.between(a,b)];print('[M/H]',a,b,len(q),f(q.M0) if len(q)>10 else '')
vt=4.74*np.hypot(d.pmra,d.pmdec)/d.parallax;q=d[(vt>120)];print('fast vt>120',len(q),f(q.M0),q.mh.median())
