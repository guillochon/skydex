import json,requests,csv,io,os,time,random,numpy as np,warnings;warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor as X
from astropy.io import fits
from astropy.wcs import WCS
C=json.load(open('ctl.json'));T='https://irsa.ipac.caltech.edu/TAP/sync'
def fr(i):
    c=C[i]
    if not os.path.exists(f'ctl/ls{i}.csv'):
        d=.022;q=f"select ra,dec,type,flux_g,flux_r,flux_i,flux_z,flux_w1,flux_w2,shape_r,shape_e1,shape_e2,sersic from ls_dr9.tractor where ra between {c['ra']-d/np.cos(np.radians(c['dec']))} and {c['ra']+d/np.cos(np.radians(c['dec']))} and dec between {c['dec']-d} and {c['dec']+d}"
        for a in range(4):
            r=requests.get('https://datalab.noirlab.edu/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=60)
            if 'flux_z' in r.text[:200]:open(f'ctl/ls{i}.csv','w').write(r.text);break
            q=q.replace('flux_i','0 as flux_i') if 'flux_i]' in r.text else q;time.sleep(3)
        else:print('ls',i,r.text[-300:])
    if not os.path.exists(f'ctl/fr{i}.csv'):
        q=f"SELECT o.em_min,a.uri FROM spherex.obscore o JOIN spherex.plane p ON o.obs_publisher_did=p.obs_publisher_did JOIN spherex.artifact a ON a.planeid=p.planeid WHERE a.producttype='science' AND CONTAINS(POINT('ICRS',{c['ra']},{c['dec']}),o.poly)=1"
        r=requests.get(T,params=dict(QUERY=q,FORMAT='csv'),timeout=200);open(f'ctl/fr{i}.csv','w').write(r.text)
    return i,open(f'ctl/fr{i}.csv').read().count('\n')
with X(4) as p:print(list(p.map(fr,range(len(C)))),flush=True)
J=[]
for i in range(len(C)):
    os.makedirs(f'ctl/{i}',exist_ok=True);R=[r['uri'] for r in csv.DictReader(open(f'ctl/fr{i}.csv')) if float(r['em_min'])<3.5e-6];random.Random(i).shuffle(R);J+=[(k,i,u) for k,u in enumerate(R[:150])]
J.sort()
def f(a):
    _,i,u=a;c=C[i];path=u.replace('ibe/data/','');fn=f'ctl/{i}/'+os.path.basename(path)
    if os.path.exists(fn):return
    for _ in range(3):
        try:
            r=requests.get('https://irsa.ipac.caltech.edu/ibe/cutout',params=dict(ra=c['ra'],dec=c['dec'],size=.035,path=path),timeout=60);r.raise_for_status();h=fits.open(io.BytesIO(r.content));hd=h['IMAGE'].header
            x,y=WCS(hd).all_world2pix(c['ra'],c['dec'],0);xa,ya=x+1-hd['CRPIX1A'],y+1-hd['CRPIX2A'];e=h['EPSF'].data;k=(abs(e['XCENTER']-xa)<=e['XWIDTH']*1.1)&(abs(e['YCENTER']-ya)<=e['YWIDTH']*1.1)
            fits.HDUList([h[0],h['IMAGE'],h['FLAGS'],h['VARIANCE'],h['ZODI'],fits.BinTableHDU(e[k],header=h['EPSF'].header,name='EPSF'),h['WCS-WAVE']]).writeto(fn+'.tmp',overwrite=True);os.replace(fn+'.tmp',fn);return
        except Exception as ex:time.sleep(2)
t=time.time()
with X(12) as p:
    for n,_ in enumerate(p.map(f,J)):
        if n%100==0:print(n,len(J),round(time.time()-t),flush=True)
print('done')
