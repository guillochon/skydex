import requests,sys
from concurrent.futures import ThreadPoolExecutor
ra,de=330.627696,77.024691
def ztf(a):
    b,k=a
    n=f'ztf_{b}_{k}.csv'
    # tile a ~0.07deg field in 4 circles
    dx,dy=[(0,0),(.05,0),(-.05,0),(0,.05),(0,-.05)][k]
    import math
    r=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',params=dict(POS=f'CIRCLE {ra+dx/math.cos(math.radians(de))} {de+dy} 0.03',BANDNAME=b,FORMAT='csv',NOBS_MIN=50,BAD_CATFLAGS_MASK=32768),timeout=280)
    open(n,'wb').write(r.content);return n,r.status_code,len(r.content),r.text[:400]
def ps1(k):
    n=f'ps1_det_{k}.csv'
    r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detections.csv',params=dict(ra=ra,dec=de,radius=0.07,pagesize=50000,page=k),timeout=280)
    open(n,'wb').write(r.content);return n,r.status_code,len(r.content),r.text[:300]
def go(j):
    try:return j[0](j[1])
    except Exception as e:return repr(e)[:200]
with ThreadPoolExecutor(5) as p:
    for r in p.map(go,[(ps1,1),(ps1,2)]+[(ztf,(b,k)) for k in range(5) for b in 'gri']):print(r,flush=True)
