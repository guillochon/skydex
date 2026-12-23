import pyvo,json,re,requests
from concurrent.futures import ThreadPoolExecutor as X
from targets import T
t=pyvo.dal.TAPService('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus')
def f(n):
    r,d=T[n]
    q=f"select o.observationID,p.productID,p.time_bounds_lower as t0,a.uri,a.contentLength as l from caom2.Observation o join caom2.Plane p on o.obsID=p.obsID join caom2.Artifact a on a.planeID=p.planeID where o.collection='VLASS' and intersects(point('ICRS',{r},{d}),p.position_bounds)=1"
    try:x=t.run_sync(q,maxrec=5000).to_table()
    except Exception as e:return n,str(e)[:300]
    return n,[[str(v) for v in w] for w in x]
o=dict(X(6).map(f,T));json.dump(o,open('raw/vlist.json','w'))
for n in T:
    print(n,len(o[n]) if isinstance(o[n],list) else o[n])
    if isinstance(o[n],list):
        for w in sorted(o[n]):
            if re.search(r'(tt[01]|alpha).*fits$|QL.*fits$|ql.*fits$',w[3]) and 'rms' not in w[3]:print('  ',w[2][:9],w[3].split('/')[-1],w[4])
