# DECam: aligned stamps, PSF-matched difference vs pre-explosion stack; aperture + control positions
import glob,re,warnings,numpy as np,csv,sys;warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy import log;log.setLevel('ERROR')
from scipy.ndimage import map_coordinates,gaussian_filter
from scipy.optimize import least_squares
RA,DE=310.407861,-61.313679;PS=.263;N=221;cd=np.cos(np.radians(DE))
g=(np.arange(N)-N//2)*PS/3600;XX,YY=np.meshgrid(-g/cd,g);rr,dd=RA+XX,DE+YY
C=[r for r in csv.DictReader(open('lsall.csv'))]
st=[(float(r['ra']),float(r['dec']),r['type'],[float(r['flux_'+b] or 0) for b in 'griz']) for r in C]
def big(im,w,ra,de,rad,sk0,sk1):
    x,y=w.all_world2pix(ra,de,0);x,y=float(x),float(y);xi,yi=int(round(x)),int(round(y));R=int(sk1)+2
    if not(R<xi<im.shape[1]-R and R<yi<im.shape[0]-R):return np.nan,np.nan
    s=im[yi-R:yi+R+1,xi-R:xi+R+1];Y,X=np.mgrid[-R:R+1,-R:R+1];r=np.hypot(X-(x-xi),Y-(y-yi));b=np.median(s[(r>sk0)&(r<sk1)]);a=np.clip(rad+.5-r,0,1);return ((s-b)*a).sum(),b
out={}
for fn in sorted(glob.glob('dec2/*.fz')):
    h=fits.open(fn);H=h[1] if len(h)>1 else h[0];im=H.data.astype(float);w=WCS(H.header);b=re.search(r'oo[id]_([griz])_',fn).group(1);k='griz'.index(b)
    mjd=h[0].header.get('MJD-OBS') or H.header.get('MJD-OBS')
    if mjd is None:mjd=Time(h[0].header['DATE-OBS']).mjd
    x,y=w.all_world2pix(rr,dd,0)
    if not(20<x[N//2,N//2]<im.shape[1]-20 and 20<y[N//2,N//2]<im.shape[0]-20):print('off',fn);continue
    s=map_coordinates(im,[y,x],order=3,cval=np.nan)
    # zero point from Legacy Survey stars across the CCD cutout region
    z=[]
    for ra,de,t,f in st:
        if t=='PSF' and 15<f[k]<800:
            F,_=big(im,w,ra,de,12,16,24)
            if np.isfinite(F) and F>0:z.append(22.5-2.5*np.log10(f[k])+2.5*np.log10(F))
    zp=np.median(z);s=(s-np.nanmedian(s))*10**(-.4*(zp-22.5)) # nanomaggies
    # seeing from the bright neighbours: second-moment free gaussian fit on isolated stars
    fw=[]
    for ra,de,t,f in st:
        if t=='PSF' and 15<f[k]<300:
            px,py=w.all_world2pix(ra,de,0);px,py=int(round(float(px))),int(round(float(py)))
            if 15<px<im.shape[1]-15 and 15<py<im.shape[0]-15:
                q=im[py-9:py+10,px-9:px+10]-np.median(im[py-14:py+15,px-14:px+15]);
                if np.isfinite(q).all() and q[9,9]>0:
                    Y,X=np.mgrid[-9:10,-9:10]
                    try:o=least_squares(lambda p:(p[0]*(1+((X-p[1])**2+(Y-p[2])**2)/p[3]**2)**-3-q).ravel(),[q.max(),0,0,4]).x;fw.append(2*abs(o[3])*np.sqrt(2**(1/3)-1)*PS)
                    except Exception:pass
    out[fn.replace('\\','/').split('/')[-1]]=(b,mjd,zp,len(z),np.std(z),np.median(fw),s);print(fn[-32:],b,round(mjd,2),round(zp,2),len(z),round(float(np.std(z)),3),'fwhm',round(np.median(fw),2),flush=True)
np.save('dec.npy',out,allow_pickle=True)
