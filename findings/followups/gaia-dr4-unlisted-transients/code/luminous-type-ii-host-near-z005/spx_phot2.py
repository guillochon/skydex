import sys,glob,os,csv,warnings,numpy as np;warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from astropy import log;log.setLevel('ERROR')
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.special import gammaincinv
from concurrent.futures import ProcessPoolExecutor
BAD=sum(1<<b for b in(0,1,2,6,7,9,10,11,15,17,19,20,22,23,24,25,26,27,28))
S=list(csv.DictReader(open('lsbright.csv')))
F=float
def key(s):return np.hypot((F(s['ra'])-310.4124166)*.4801,F(s['dec'])+61.3122103)
S.sort(key=key)
GAL,rest=S[0],S[1:]
rs=6.2/10
def prof(s,J,OS):
    n=max(F(s['sersic']),.5) if s['type'] not in('REX',) else 1;re=F(s['shape_r']);e1,e2=F(s['shape_e1']),F(s['shape_e2'])
    e=np.hypot(e1,e2);q=(1-e)/(1+e);pa=.5*np.arctan2(e2,e1) # E of N
    h=6*OS;yy,xx=np.mgrid[-h:h+1,-h:h+1]/OS
    E=(J[0,0]*xx+J[0,1]*yy)*3600;N=(J[1,0]*xx+J[1,1]*yy)*3600
    mj=N*np.cos(pa)+E*np.sin(pa);mn=-N*np.sin(pa)+E*np.cos(pa)
    r=np.hypot(mj,mn/q)/re/np.sqrt(1) ;b=gammaincinv(2*n,.5);I=np.exp(-b*(r**(1/n)-1))*(r<4);return I/I.sum()
def one(fn):
    try:
        h=fits.open(fn);hd=h['IMAGE'].header;im=h['IMAGE'].data.astype(float)-h['ZODI'].data;v=h['VARIANCE'].data.astype(float);fl=h['FLAGS'].data;ny,nx=im.shape;w=WCS(hd)
        x,y=w.all_world2pix([F(s['ra']) for s in S],[F(s['dec']) for s in S],0)
        if not(2<x[0]<nx-3 and 2<y[0]<ny-3):return None
        xa,ya=x[0]+1-hd['CRPIX1A'],y[0]+1-hd['CRPIX2A'];ww=h['WCS-WAVE'].data;g=(ww['Y'][0].astype(float),ww['X'][0].astype(float))
        lam,dl=[RGI(g,ww['VALUES'][0][...,i])([ya+1,xa+1])[0] for i in(0,1)]
        e=h['EPSF'].data;ep=e['EPSF'][np.argmin((e['XCENTER']-xa)**2+(e['YCENTER']-ya)**2)].astype(float);osf=int(round(h['EPSF'].header['OVSMPX']))
        r0=np.array(w.all_pix2world([[x[0],y[0]],[x[0]+1,y[0]],[x[0],y[0]+1]],0));c=np.cos(np.radians(r0[0,1]))
        J=np.array([[(r0[1,0]-r0[0,0])*c,(r0[2,0]-r0[0,0])*c],[r0[1,1]-r0[0,1],r0[2,1]-r0[0,1]]]);om=abs(np.linalg.det(J))*(np.pi/180)**2
        cols=[];yy,xx=np.mgrid[0:ny,0:nx]
        for s,a,b in zip(S,x,y):
            k=ep if s['type']=='PSF' else fftconvolve(np.pad(ep,6*osf),prof(s,J,osf),mode='same')
            m=(k.shape[0]-1)/2;cols.append(map_coordinates(k,[(m+osf*(yy-b)).ravel(),(m+osf*(xx-a)).ravel()],order=1).reshape(ny,nx)*osf**2)
        nb=len(cols);cols+=[np.ones((ny,nx)),(xx-nx/2)/nx,(yy-ny/2)/ny]
        ok=((fl&BAD)==0)&np.isfinite(im)&(v>0);core=np.hypot(xx-x[0],yy-y[0])<1.8
        if ok[core].mean()<.75:return None
        keep=[i for i in range(len(cols)) if i<3 or i>=nb or cols[i][ok].sum()>.3]
        for it in range(2):
            M=np.array([cols[i][ok] for i in keep]).T/np.sqrt(v[ok])[:,None];A,*_=np.linalg.lstsq(M,im[ok]/np.sqrt(v[ok]),rcond=None);R=np.zeros((ny,nx));R[ok]=im[ok]/np.sqrt(v[ok])-M@A
            if it==0:ok&=~((abs(R)>5)&~core)
        C=np.linalg.pinv(M.T@M);k=om*1e12;c2=(R[ok]**2).sum()/(ok.sum()-len(keep))
        return dict(f=os.path.basename(fn),mjd=hd['MJD-AVG'],lam=lam,dl=dl,gal=A[0]*k,egal=np.sqrt(C[0,0])*k,star=A[1]*k,estar=np.sqrt(C[1,1])*k,cov=C[0,1]*k*k,sn=A[keep.index(2)]*k if 2 in keep else np.nan,esn=np.sqrt(C[keep.index(2),keep.index(2)])*k if 2 in keep else np.nan,c2=c2)
    except Exception as ex:return dict(f=os.path.basename(fn),err=repr(ex)[:150])
if __name__=='__main__':
    print([ (s['type'],s['ra'],s['dec'],s['flux_z']) for s in S])
    with ProcessPoolExecutor(3) as p:R=[r for r in p.map(one,sorted(glob.glob('cut/*.fits')),chunksize=8) if r]
    er=[r for r in R if 'err' in r];R=[r for r in R if 'err' not in r];print(len(R),len(er),er[:2])
    w=csv.DictWriter(open('spx2.csv','w',newline=''),R[0].keys());w.writeheader();w.writerows(sorted(R,key=lambda r:r['lam']))
