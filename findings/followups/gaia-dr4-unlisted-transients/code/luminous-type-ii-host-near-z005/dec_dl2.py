import json,requests,os,time
from concurrent.futures import ThreadPoolExecutor as X
L=[x for x in json.load(open('dec.json')) if x['hdu']]
def f(x):
    fn='dec2/'+x['archive_filename'].split('/')[-1].replace('.fits.fz','')+'.fits.fz'
    if os.path.exists(fn):return 'skip'
    for a in range(3):
        try:
            r=requests.get(f"https://astroarchive.noirlab.edu/api/retrieve/{x['md5sum']}/?hdus=0,{x['hdu']+1}",timeout=120);r.raise_for_status();open(fn,'wb').write(r.content);return fn,len(r.content)
        except Exception as e:err=repr(e)[:100];time.sleep(3)
    return 'FAIL',fn,err
print(len(L))
with X(6) as p:
    for o in p.map(f,L):print(o,flush=True)
print('done')
