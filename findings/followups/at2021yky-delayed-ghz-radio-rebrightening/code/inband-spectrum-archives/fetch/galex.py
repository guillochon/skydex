import requests,pandas as pd,numpy as np
r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/galex/cone.json',params=dict(ra=16.959277,dec=27.314787,radius=.22),timeout=60) if 0 else requests.get('https://mast.stsci.edu/api/v0/invoke',params=dict(request='{"service":"Mast.Galex.Catalog","params":{"ra":16.959277,"dec":27.314787,"radius":0.22},"format":"json","pagesize":5000,"page":1}'),timeout=90)
j=r.json();d=pd.DataFrame(j['data']);print(len(d),list(d.columns)[:60])
d['s']=np.hypot((d.ra-16.959277)*.8885,d.dec-27.314787)*3600;print(d.sort_values('s')[[c for c in ('s','survey','fuv_mag','fuv_magerr','nuv_mag','nuv_magerr','nuv_exptime','e_bv')if c in d]].head(6).to_string())
d=d[(d.nuv_mag>0)].sort_values('nuv_magerr').copy();keep=[]
for i,x in d.iterrows():
    if all(np.hypot((x.ra-y.ra)*.8885,x.dec-y.dec)*3600>4 for y in keep):keep.append(x)
k=pd.DataFrame(keep)[['ra','dec','fuv_mag','fuv_magerr','nuv_mag','nuv_magerr']];k.to_csv('raw/galex.csv',index=False);print(len(k))
