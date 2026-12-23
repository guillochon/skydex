import requests,os,numpy as np,pandas as pd
if not os.path.exists('raw/sdss2.csv'):
    q="select p.ra,p.dec,p.type,p.psfMag_u u,p.psfMag_g g,p.psfMag_r r,p.modelMag_g mg,p.petroR50_g r50 from photoprimary p join dbo.fGetNearbyObjEq(16.959277,27.314787,12) n on n.objid=p.objid where p.psfMag_g<21.5"
    open('raw/sdss2.csv','w').write(requests.get('https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',params=dict(cmd=q,format='csv'),timeout=60).text)
