import requests,json,os
from concurrent.futures import ThreadPoolExecutor
B='https://api-lsst.alerce.online/stamps_api/stamp'; s=requests.Session()
d=json.load(open('antares.json'))['data']; O=str(d[0]['attributes']['properties']['lsst_diaSource_diaObjectId'])
def g(a):
    i,t=a; f=f'stamps/{i}_{t}.fits'
    if os.path.exists(f): return 1
    for k in range(3):
        try:
            r=s.get(B,params=dict(oid=O,measurement_id=i,stamp_type='cutout'+t,file_format='fits',survey_id='lsst',is_compressed='false'),timeout=25)
            if r.ok and r.content[:6]==b'SIMPLE': open(f,'wb').write(r.content); return 1
        except Exception: pass
        import time; time.sleep(1.5)
    return 0
L=[(str(x['attributes']['properties']['lsst_diaSource_diaSourceId']),t) for t in("Difference",) for x in d]
with ThreadPoolExecutor(1) as ex: r=list(ex.map(g,L))
print(sum(r),len(r))
