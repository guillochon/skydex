import requests
q="""SELECT dp_id,obs_collection,dataproduct_subtype,t_min,t_exptime,em_min,em_max,access_url,access_estsize,filter FROM ivoa.ObsCore WHERE INTERSECTS(s_region,CIRCLE('',129.96091,-47.974965,0.003))=1"""
r=requests.get('https://archive.eso.org/tap_obs/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=2000,QUERY=q),timeout=120)
open('eso.csv','w').write(r.text);print(r.status_code,len(r.text))
import csv,io
for x in sorted(csv.DictReader(io.StringIO(r.text)),key=lambda x:(x['obs_collection'],x['dataproduct_subtype'],x['t_min'])): print(x['dp_id'],x['obs_collection'],x['dataproduct_subtype'],x['t_min'],x['t_exptime'],x['filter'],x['access_estsize'])
