"""Pan-STARRS single-epoch warps: fetch only the compressed rows near the star with byte ranges, rebuild a small FITS."""
import requests,os,struct,sys,numpy as np,pandas as pd,warnings;warnings.simplefilter('ignore')
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
w=pd.read_csv('raw_ps1warp.txt',sep=r'\s+');H=500
def rng(u,a,b):
    for i in range(4):
        try:
            r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=40)
            if r.status_code==206: return r.content
        except Exception: pass
    raise IOError('range')
def one(r):
    o=f'warps/{r.shortname}'
    if os.path.exists(o): return 'have'
    u='https://ps1images.stsci.edu'+r.filename
    b=rng(u,0,120000)
    k=[i for i in range(len(b)//2880) if b[i*2880:i*2880+8]==b'XTENSION'][0]
    e=k
    while True:
        blk=b[e*2880:(e+1)*2880];e+=1
        if any(blk[j:j+80].strip()==b'END' for j in range(0,2880,80)): break
    h=fits.Header.fromstring(b[k*2880:e*2880].decode('latin1'));n1,n2=h['NAXIS1'],h['NAXIS2'];th=h.get('THEAP',n1*n2)
    t=b[e*2880:e*2880+n1*n2]
    im=h.copy()
    for a in ('CTYPE1','CTYPE2'): im[a]=h[a]
    hh=fits.Header();[hh.__setitem__(c,h[c]) for c in h if c[:4] in('CRPI','CRVA','CTYP','CDEL','PC00','CD1_','CD2_')]
    for c in list(hh):
        if c.startswith('PC00'): hh[c.replace('PC00','PC')[:2]+str(int(c[2:5]))+'_'+str(int(c[5:8]))]=hh[c];del hh[c]
    x,y=WCS(hh).all_world2pix(291.701279,-0.5682,0);y=int(y);a,z=max(0,y-H),min(n2,y+H)
    if '1QB' in h['TFORM1'] or n1!=8: 
        if n1<8: return 'fmt'
    D=np.frombuffer(t,'>i4').reshape(n2,-1)[a:z].copy();off0=D[:,1].min();end=(D[:,1]+D[:,0]).max()
    heap=rng(u,e*2880+th+off0,e*2880+th+end-1);D[:,1]-=off0
    N=h.copy();N['NAXIS2']=z-a;N['ZNAXIS2']=z-a;N['PCOUNT']=len(heap);N['CRPIX2']-=a
    for c in ('THEAP','CHECKSUM','DATASUM','ZHECKSUM','ZDATASUM'): N.remove(c,ignore_missing=True)
    d=D.tobytes()+heap;d+=b'\0'*(-len(d)%2880)
    raw=b[:k*2880]+N.tostring().encode('latin1')+d
    import io
    f=fits.open(io.BytesIO(raw));c=f[1];xa=max(0,int(x)-H);img=c.data[:,xa:int(x)+H].astype('f4');q=c.header.copy()
    for kk in list(q):
        if kk.startswith('PC00'): q['PC%d_%d'%(int(kk[2:5]),int(kk[5:8]))]=q[kk];del q[kk]
    q['CRPIX1']-=xa
    fits.writeto(o,img,q,overwrite=True);return 'ok'
def t(r):
    try: return one(r)
    except Exception as x: return repr(x)[:100]
if __name__=='__main__':
    v=w[w['filter']!='y'];n=int(sys.argv[1]) if len(sys.argv)>1 else 999
    with ThreadPoolExecutor(4) as p: R=list(p.map(t,list(v.itertuples())[:n]))
    print(pd.Series(R).value_counts())
