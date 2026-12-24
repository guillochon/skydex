import json,re,sys,os,glob,requests,warnings,numpy as np;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
ra,de=180.863068,-3.864037;R={}
for f in glob.glob('decam_*.json'):
    try:L=json.load(open(f))[1:]
    except Exception:continue
    for r in L:
        if None in(r['ra_center'],r['dec_center']) or not str(r['ifilter'])[:1] in'grizVM':continue
        n=r['archive_filename'].split('/')[-1]
        if n.startswith('tu') or abs(float(r['ra_center'])-ra)>1.12 or abs(float(r['dec_center'])-de)>1:continue
        k=n[:17];pr=('v2' in n)*3+('_v1' in n)*2+('ta' in n)
        if k not in R or pr>R[k][0]:R[k]=(pr,r['md5sum'],n[:-8])
WU,WV=2110,1085;LAY=json.load(open('layout.json'));C0={}
for f in glob.glob('decam_*.json'):
    try:L=json.load(open(f))[1:]
    except Exception:continue
    C0.update({r['md5sum']:(float(r['ra_center']),float(r['dec_center'])) for r in L if r['ra_center'] and r['dec_center']})
J=[v[1:] for k,v in sorted(R.items(),reverse=True)]
def go(a):
    m,n=a;o=f'cut/{n}.fits'
    if os.path.exists(o):return n,'have'
    try:
        c0=C0[m];b=None
        for i,(cc,dx,dy) in LAY.items():
            u=(ra-c0[0]-dx)*.9977*3600/.2626;v=(de-c0[1]-dy)*3600/.2626
            for U,V in((u,v),):
                if abs(U)<WU and abs(V)<WV:q=max(abs(U)/WU,abs(V)/WV);b=min(b or (9,),(q,int(i)+1,cc))
        if b is None:return n,'off chip'
        b=(b[1],b[2],round(b[0],2))
        x=requests.get(f'https://astroarchive.noirlab.edu/api/retrieve/{m}/?hdus=0,{b[0]}',timeout=200)
        if not x.ok:return n,b,x.status_code,x.text[:80]
        open(o,'wb').write(x.content);h=fits.open(o);w=WCS(h[1].header);return n,b,h[1].header.get('CCDNUM'),w.all_world2pix([[ra,de]],0,quiet=True)[0].round(),h[1].header.get('FWHM'),len(x.content)//1000
    except Exception as e:return n,repr(e)[:110]
print(len(J))
with ThreadPoolExecutor(5) as p:
    for z in p.map(go,J):print(*z,flush=True)
