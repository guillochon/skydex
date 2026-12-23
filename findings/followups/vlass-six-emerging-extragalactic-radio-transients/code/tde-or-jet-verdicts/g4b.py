import requests,re,sys
from concurrent.futures import ThreadPoolExecutor as X
S={'J2202':2696456678328766976,'J1346':1451831578935009664,'J0738':895747796454853376,'J0847':690757459911952768,'J1526':1277732880569234304}
def f(n):
    for k in range(3):
        try:
            r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',ID=str(S[n]),RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='csv'),timeout=200)
            if r.status_code==200:open(f'raw/gep_{n}.zip','wb').write(r.content);return n,len(r.content),r.content[:200]
            e=r.status_code,re.sub('<[^>]+>|\s+',' ',r.text)[-300:]
        except Exception as z:e=repr(z)[:100]
    return n,e
with X(5) as p:
    for o in p.map(f,S):print(*o,flush=True)
