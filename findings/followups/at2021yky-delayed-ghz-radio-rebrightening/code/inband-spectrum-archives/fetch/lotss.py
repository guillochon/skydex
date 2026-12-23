import pyvo,warnings;warnings.filterwarnings('ignore')
t=pyvo.dal.TAPService('https://vo.astron.nl/tap')
for tb in('pointings','mosaics'):
    c=t.run_sync(f"select column_name from tap_schema.columns where table_name='lotss_dr3.{tb}'").to_table();print(tb,[str(x) for x in c['column_name']])
c=t.run_sync("select * from lotss_dr3.main_sources where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',17.42,27.5,0.9))",maxrec=20000).to_table();c.write('raw/lotss3.ecsv',overwrite=True,format='ascii.ecsv');print(len(c),c.colnames)
import numpy as np
r=np.hypot((np.array(c['ra'])-16.959277)*.8885,np.array(c['dec'])-27.314787)*3600;i=np.argsort(r)[:3];print(r[i])
try:
    p=t.run_sync("select * from lotss_dr3.pointings",maxrec=5000).to_table();p.write('raw/lotpt.ecsv',overwrite=True,format='ascii.ecsv')
    rc=[x for x in p.colnames if 'ra' in x.lower()];print(rc,p[:1])
except Exception as e:print(e)
