import pandas as pd,requests
from concurrent.futures import ThreadPoolExecutor
T=pd.read_csv('eso.csv');T=T[(T.dataproduct_type=='image')&T.obs_collection.isin(['VST-ATLAS','VIKING','KIDS'])].drop_duplicates('dp_id')
def go(r):
    n='cut/%s_%s_%.2f_%s.fits'%(r.obs_collection.replace('-',''),str(r['filter'])[:2].strip('_'),r.t_min,r.dp_id[-6:].replace('.',''))
    try:
        x=requests.get('https://dataportal.eso.org/dataPortal/soda/sync',params=dict(ID=r.dp_id,CIRCLE='180.863068 -3.864037 0.1'),timeout=75)
        if x.ok:open(n,'wb').write(x.content)
        return n,x.status_code,len(x.content),x.content[:60]
    except Exception as e:return n,repr(e)[:90]
with ThreadPoolExecutor(8) as p:
    for z in p.map(go,[r for _,r in T.iterrows()]):print(z,flush=True)
