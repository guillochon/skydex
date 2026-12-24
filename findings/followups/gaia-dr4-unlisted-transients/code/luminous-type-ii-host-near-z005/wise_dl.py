import requests,csv,os,time
from concurrent.futures import ThreadPoolExecutor as X
L=[]
for k,d in (('aws','allsky/4band_p1bm_frm'),('neo','neowiser/p1bm_frm')):
    for r in csv.DictReader(open(f'wl_{k}.csv')):
        if r['band'] in '12': L.append((d,r['scan_id'],int(r['frame_num']),r['band']))
def f(a):
    d,s,n,b=a
    for t in ('int','unc'):
        fn=f'wise/{s}{n:03d}-w{b}-{t}.fits'
        if os.path.exists(fn):continue
        u=f'https://irsa.ipac.caltech.edu/ibe/data/wise/{d}/{s[-2:]}/{s}/{n:03d}/{s}{n:03d}-w{b}-{t}-1b.fits'+('.gz' if t=='unc' else '')
        for q in range(3):
            try:
                r=requests.get(u,params=dict(center='310.4090,-61.3130',size='200arcsec',gzip='false'),timeout=40);r.raise_for_status();open(fn,'wb').write(r.content);break
            except Exception as e:err=e;time.sleep(2)
        else:return 'FAIL '+u+repr(err)[:80]
    return 'ok'
t=time.time()
with X(8) as p:
    for i,o in enumerate(p.map(f,L)):
        if o!='ok' or i%100==0:print(i,len(L),o,round(time.time()-t),flush=True)
print('done')
