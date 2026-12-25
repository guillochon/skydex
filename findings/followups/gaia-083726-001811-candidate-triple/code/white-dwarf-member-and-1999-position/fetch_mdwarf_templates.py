import requests,io,sys,numpy as np
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
def go(hp):
    B=f'https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/bright/{hp//100}/{hp}/';o=[]
    try:
        r=requests.get(B+f'redrock-main-bright-{hp}.fits',timeout=40)
        if r.status_code!=200:return hp,r.status_code,o
        h=fits.open(io.BytesIO(r.content));z=h['REDSHIFTS'].data;f=h['FIBERMAP'].data
        g,rr,zz=[np.maximum(f['FLUX_'+b],1e-3) for b in 'GRZ'];rz=2.5*np.log10(zz/rr);gr=2.5*np.log10(rr/g)
        I=np.where((z['SPECTYPE']=='STAR')&(rz>2.2)&(rz<2.8)&(gr>1.4)&(gr<1.75)&(rr>18)&(z['ZWARN']==0))[0]
        I=sorted(I,key=lambda i:-g[i])[:2]
        if not I:return hp,'none',o
        c=fits.open(B+f'coadd-main-bright-{hp}.fits',use_fsspec=True)
        for i in I:o.append((float(rz[i]),float(gr[i]),float(z['Z'][i]),float(rr[i]),c['B_FLUX'].section[int(i)],c['B_IVAR'].section[int(i)]))
        return hp,'ok',o
    except Exception as e:return hp,repr(e)[:80],o
A=[]
with ThreadPoolExecutor(6) as p:
    for hp,s,o in p.map(go,[21872+d for d in (-3,-2,-1,1,2,3,4,5,-4,-5,6,7)]):
        print(hp,s,[tuple(round(x,4) for x in a[:4])+(round(float(np.nanmedian(a[4]*np.sqrt(a[5]))),1),) for a in o],flush=True);A+=o
np.savez('bt.npz',n=len(A),**{f'w{i}':np.load('desi.npz')['wB']/(1+a[2]) for i,a in enumerate(A)},**{f'f{i}':a[4] for i,a in enumerate(A)},**{f'v{i}':a[5] for i,a in enumerate(A)})
