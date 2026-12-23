import requests,os
from concurrent.futures import ThreadPoolExecutor as X
B='https://heasarc.gsfc.nasa.gov/FTP/srg/data/erosita/erass1/obs/'
J=[('J0006',B+'123/002/EXP_010/eb01_002123_020_EventList_c010.fits.gz'),('J0006',B+'123/002/DET_010/eb01_002123_024_ExposureMap_c010.fits.gz'),('J0847',B+'066/131/EXP_010/em01_131066_020_EventList_c010.fits.gz'),('J0847',B+'066/131/DET_010/em01_131066_024_ExposureMap_c010.fits.gz')]
def g(a):
    n,u=a;o=f'xray/{n}_{u.split("/")[-1]}'
    if not os.path.exists(o):
        c=requests.get(u,timeout=500).content;open(o,'wb').write(c)
    return o,os.path.getsize(o)
with X(4) as p:
    for r in p.map(g,J):print(*r,flush=True)
