import requests,os
from concurrent.futures import ThreadPoolExecutor as X
P='359.739042 18.215512 0.25';J=[]
for e in('1.2','2.2','3.2'):
    b=f'nrao:VLASS/VLASS{e}'
    J+=[(f'{b}.ql.T15t32.J235831+183000.10.2048.v1.I.iter1.image.pbcor.tt0.subim.fits',f'vl/ql{e}_tt0.fits')]
    J+=[(f'{b}.se.T15t32.J235831+183000.06.2048.v1.I.iter3.image.pbcor.tt{k}.subim.fits',f'vl/se{e}_tt{k}.fits') for k in(0,1)]
    if e!='2.2':J+=[(f'{b}.se.T15t32.J235831+183000.06.2048.v1.I.catalog.csv',f'vl/se{e}_cat.csv')]
def f(a):
    u,o=a
    if os.path.exists(o):return o,'have'
    for k in range(3):
        try:
            if o.endswith('csv'):q=requests.get('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/'+u,timeout=100)
            else:q=requests.get('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync',params={'ID':u,'CIRCLE':P},timeout=300)
            if q.status_code==200:open(o,'wb').write(q.content);return o,len(q.content),q.content[:6]
            z=q.status_code,q.text[:80]
        except Exception as r:z=repr(r)[:80]
    return o,z
with X(6) as p:
    for r in p.map(f,J):print(*r,flush=True)
