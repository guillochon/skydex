import csv,requests,os,time,sys,collections
from concurrent.futures import ThreadPoolExecutor as X
L=list(csv.DictReader(open('zcut/list.csv')));N=int(sys.argv[1]);TM=float(sys.argv[2]);C=collections.Counter()
yr=lambda l:(float(l['jd'])-2451545)/365.25+2000
L=[l for l in L if l['filt']=='zg']+[l for l in L if l['filt']=='zr'][::2];t0=time.time()
def f(l):
    d,fi,c,q=l['file'].split('_');o=f"zcut/{l['file']}.fits"
    if os.path.exists(o) and os.path.getsize(o)>300000:return 1
    for k in range(6):
        if time.time()-t0>TM:return 0
        try:
            r=requests.get(f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{d[:4]}/{d[4:8]}/{d[8:]}/ztf_{d}_{int(fi):06d}_{l['filt']}_c{int(c):02d}_o_q{q}_sciimg.fits",params=dict(center='114.704622,36.48292',size='420arcsec',gzip='false'),timeout=15);C[r.status_code]+=1
            if r.content[:6]==b'SIMPLE':open(o,'wb').write(r.content);return 1
        except Exception as e:C[type(e).__name__+str(e)[:70]]+=1
        time.sleep(1.5*(k+1))
    return 0
with X(N) as p:print(N,sum(p.map(f,L)),len(L),round(time.time()-t0),dict(C))
