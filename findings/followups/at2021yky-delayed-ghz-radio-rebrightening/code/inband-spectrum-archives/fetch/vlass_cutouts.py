import requests,re
from concurrent.futures import ThreadPoolExecutor
B='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/'
def f(a):
    e,k=a;p=f'VLASS{e}.T17t02.J010941+273000.{k}'
    r=requests.get(B+'datalink',params={'ID':f'ivo://cadc.nrc.ca/VLASS?VLASS{e}.T17t02.J010941+273000/{p}'},timeout=60)
    ids=sorted(set(re.findall(r'(?:cadc|nrao):VLASS/[^<&"\s]+?\.fits',r.text)));out=[f'{e} {k} {r.status_code} {len(ids)}']+ids
    for i in ids:
        if not re.search(r'tt[01]|alpha',i) or 'rms' in i:continue
        n='raw/vl/'+re.sub('[^A-Za-z0-9._-]','_',i.split('/')[-1])
        q=requests.get(B+'sync',params={'ID':i,'CIRCLE':'16.959277 27.314787 0.2'},timeout=300)
        open(n,'wb').write(q.content);out.append(f'   {n} {q.status_code} {len(q.content)}')
    return '\n'.join(out)
with ThreadPoolExecutor(3) as ex:
    for o in ex.map(f,[(e,k) for e in('3.2','2.2','1.2','4.2') for k in('continuum_imaging','quicklook')]):print(o,flush=True)
