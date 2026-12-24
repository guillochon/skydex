import requests,csv,os,time
from concurrent.futures import ThreadPoolExecutor as X
ra,de=359.739042,18.215512;S=requests.Session()
L=[l for l in csv.DictReader(open('raw/ztfmeta.csv')) if 2458480<float(l['obsjd'])<2458990 and float(l['seeing'])<3.6 and int(l['infobits'])<33554432 and int(l['infobits'])==0]
print(len(L))
def f(l):
    d=l['filefracday'];b=f"{d}_{l['filtercode']}"
    base=f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{d[:4]}/{d[4:8]}/{d[8:]}/ztf_{d}_{int(l['field']):06d}_{l['filtercode']}_c{int(l['ccdid']):02d}_o_q{l['qid']}_"
    out=[]
    for s,p in(('scimrefdiffimg.fits.fz',f'?center={ra},{de}&size=300arcsec&gzip=false'),('diffimgpsf.fits','')):
        o=f"ztf/{b}_{s.split('.')[0]}.fits"
        if not os.path.exists(o):
            for k in range(5):
                try:
                    q=S.get(base+s+p,timeout=60)
                    if q.content[:6]==b'SIMPLE':open(o,'wb').write(q.content);break
                    e=q.status_code,q.text[:80]
                except Exception as z:e=repr(z)[:80]
                time.sleep(4+3*k)
            else:out.append((b,s,e))
    return out
with X(3) as p:
    n=0
    for o in p.map(f,L):
        n+=1
        if o:print(o,flush=True)
print('done',n)
