import json,re,requests,os
from targets import T
from concurrent.futures import ThreadPoolExecutor as X
v=json.load(open('raw/vlist.json'));J=[]
for n in T:
    for w in v[n]:
        m=re.search(r'VLASS(\d\.\d)\.(ql|se)\..*(tt[01])\.subim\.fits$',w[3])
        if m and '.rms.' not in w[3]:J.append((n,w[3],f'raw/vl/{n}_{m[1]}_{m[2]}_{m[3]}.fits'))
J=sorted(set(J))
def f(a):
    n,u,o=a
    if os.path.exists(o):return o,'have'
    for k in range(3):
        try:
            q=requests.get('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync',params={'ID':u,'CIRCLE':f'{T[n][0]} {T[n][1]} 0.25'},timeout=300)
            if q.status_code==200 and q.content[:6]==b'SIMPLE':open(o,'wb').write(q.content);return o,len(q.content)
            e=q.status_code,q.text[:80]
        except Exception as z:e=repr(z)[:80]
    return o,e
with X(6) as p:
    for r in p.map(f,J):print(*r,flush=True)
