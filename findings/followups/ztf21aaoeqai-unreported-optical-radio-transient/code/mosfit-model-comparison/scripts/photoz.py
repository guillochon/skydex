# Row of LS DR10.1 photo-z sweep for brick 192719 objid 4180 through HTTP range reads
import requests,io,numpy as np
from astropy.io import fits
S=requests.Session()
def rng(u,a,n):
    r=S.get(u,headers={'Range':f'bytes={a}-{a+n-1}'},timeout=40); assert r.status_code==206,r.status_code; return r.content
def hdr(u):
    buf=rng(u,0,2880*40); p=0; hs=[]
    for _ in range(2):
        q=p
        while True:
            blk=buf[q:q+2880]; q+=2880
            if any(blk[i:i+80].rstrip()==b'END' for i in range(0,2880,80)): break
        hs.append(fits.Header.fromstring(buf[p:q].decode('ascii'))); p=q
    return hs[1],p
def table(u):
    h,off=hdr(u); w=h['NAXIS1']
    dt=fits.BinTableHDU.from_columns(fits.ColDefs([fits.Column(name=h[f'TTYPE{i}'],format=h[f'TFORM{i}']) for i in range(1,h['TFIELDS']+1)])).data.dtype.newbyteorder('>')
    assert dt.itemsize==w
    return h['NAXIS2'],lambda i,m=1: np.frombuffer(rng(u,off+i*w,m*w),dt)
b='https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/sweep/10.1'

RA,DEC=168.66904246,-24.86673610
n,g=table(b+'/sweep-165m025-170m020.fits'); n2,g2=table(b+'-photo-z/sweep-165m025-170m020-pz.fits'); assert n==n2
def find(x):
    lo,hi=0,n
    while hi-lo>1:
        m=(lo+hi)//2
        if float(g(m)['RA'][0])<x: lo=m
        else: hi=m
    return lo
i0,i1=find(RA-0.01),find(RA+0.01)+2
A=g(i0,i1-i0); P=g2(i0,i1-i0); assert (A['OBJID']==P['OBJID']).all()
d=np.hypot((A['RA']-RA)*np.cos(np.radians(DEC)),A['DEC']-DEC)*3600
for k in np.argsort(d)[:3]:
    print('sep',round(d[k],2),[(c,A[k][c]) for c in ('BRICKID','OBJID','TYPE','FLUX_G','FLUX_R','FLUX_I','FLUX_Z','FLUX_W1','FLUX_IVAR_G','FLUX_IVAR_R','FLUX_IVAR_I','FLUX_IVAR_Z','FLUX_IVAR_W1','NOBS_G','NOBS_R','NOBS_I','NOBS_Z','FRACFLUX_R','SHAPE_R','EBV','MW_TRANSMISSION_R')])
    print('   ',[(c,P[k][c]) for c in P.dtype.names if 'Z_' in c])
