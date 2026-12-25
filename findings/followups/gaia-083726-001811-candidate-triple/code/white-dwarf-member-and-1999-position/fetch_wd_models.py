import requests,re,io,numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
t=open('mod/svo.xml').read()
rows=re.findall(r'<TR>(.*?)</TR>',t,re.S);U=[]
for r in rows:
    c=[x.strip() for x in re.findall(r'<TD>(.*?)</TD>',r,re.S)]
    n=' '.join(c);u=re.search(r'(http[^\s\]<]*ssap[^\s\]<]*fid[^\s\]<]*)',n)
    if u:U.append((n,u.group(1).replace('&amp;','&')))
print(len(rows),len(U),U[:1])
def g(a):
    n,u=a;m=re.search(r'teff[^0-9]*(\d+)[^0-9]+logg[^0-9]*([\d.]+)',n)
    k=(m.group(1),m.group(2)) if m else ('x',re.search(r'fid=(\d+)',u).group(1))
    if m and not(7.4<float(k[1])<8.8):return
    try:
        r=requests.get(u,params=None if 'format' in u else {'format':'ascii'},timeout=50);open(f'mod/k_{k[0]}_{k[1]}.txt','wb').write(r.content);return k,len(r.content)
    except Exception as e:return k,repr(e)[:60]
def f(b):
    r=requests.get('http://svo2.cab.inta-csic.es/theory/fps/getdata.php',params=dict(format='ascii',id=b),timeout=50);open('mod/f_'+b.replace('/','_'),'wb').write(r.content);return b,len(r.content)
def rv(_):
    o=[]
    for v in ['v1.0','v1.1']:
        r=requests.get(f'https://data.desi.lbl.gov/public/dr1/vac/dr1/mws/iron/{v}/healpix/sv1/other/218/21872/rvtab_coadd-sv1-other-21872.fits',timeout=50)
        if r.status_code==200:
            d=fits.open(io.BytesIO(r.content))[1].data;i=np.where(d['TARGETID']==39627792937126884)[0]
            o.append((v,{k:str(d[k][i]) for k in ['VRAD','VRAD_ERR','VRAD_SKEW','TEFF','LOGG','FEH','ALPHAFE','VSINI','RVS_WARN','SN_B','SN_R','SN_Z'] if k in d.names}))
        else:o.append((v,r.status_code))
    return o
with ThreadPoolExecutor(12) as p:
    a=p.map(g,U);b=p.map(f,['CTIO/DECam.g','CTIO/DECam.r','CTIO/DECam.z','GALEX/GALEX.NUV','SLOAN/SDSS.u']);c=p.submit(rv,0)
    a=[x for x in a if x];print(len(a),a[:3],a[-2:]);print(list(b));print(c.result())
