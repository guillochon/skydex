import requests
r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv',params=dict(ra=330.627696,dec=77.024691,radius=0.06,pagesize=50000,columns='[objID,obsTime,filterID,ra,dec,raErr,decErr,psfFlux,psfFluxErr,psfQfPerfect,airMass,imageID,infoFlag2,skyCellID]'.strip('[]').split(',')),timeout=110)
open('ps1_det.csv','wb').write(r.content);print(r.status_code,len(r.content),r.text[:400])
