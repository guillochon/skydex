import requests,re
from concurrent.futures import ThreadPoolExecutor
r=requests.get('https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',params=dict(format='csv',cmd="select distinct p.run,p.rerun,p.camcol,p.field,p.mjd from photoobjall p, dbo.fGetNearbyObjAllEq(129.361335,0.303153,0.1) n where n.objid=p.objid"),timeout=50);print(r.text)
F=[l.split(',') for l in r.text.splitlines()[2:]]
def go(a):
    (run,rr,cc,f,m),b=a;n=f'frame-{b}-{int(run):06d}-{cc}-{int(f):04d}.fits.bz2'
    q=requests.get(f'https://data.sdss.org/sas/dr17/eboss/photoObj/frames/{rr}/{run}/{cc}/{n}',timeout=90)
    if q.status_code==200:open(n,'wb').write(q.content)
    return n,q.status_code,len(q.content)
with ThreadPoolExecutor(5) as p:
    for x in p.map(go,[(f,b) for f in F for b in 'ugriz']):print(x,flush=True)
