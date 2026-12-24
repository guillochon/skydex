import csv,requests,os
from concurrent.futures import ThreadPoolExecutor
rows=[r for r in csv.DictReader(open('eso.csv')) if r['obs_collection'] in('VVVX','VPHASplus') and r['dataproduct_subtype']=='pawprint' ]
def go(r):
    f='vvv/%s_%s_%s.fits'%(r['filter'],r['t_min'],r['dp_id'][-6:].replace('.','')+r['dp_id'][4:14])
    if os.path.exists(f) and os.path.getsize(f)>20000: return
    for k in range(3):
        try:
            q=requests.get('https://dataportal.eso.org/dataPortal/soda/sync',params=dict(ID='ivo://eso.org/ID?'+r['dp_id'],CIRCLE='129.96091 -47.974965 0.055'),timeout=100)
            if q.status_code==200: open(f,'wb').write(q.content);return
            e=q.status_code,q.text[:150]
        except Exception as x: e=x
    print(f,e)
with ThreadPoolExecutor(3) as p: list(p.map(go,rows))
