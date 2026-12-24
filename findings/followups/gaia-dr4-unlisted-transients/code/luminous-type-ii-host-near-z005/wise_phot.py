# joint forced photometry on single WISE exposures: galaxy(PSF-blend), star, transient; per half-year epochs, with control positions
import glob,re,csv,warnings,numpy as np;warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from astropy import log;log.setLevel('ERROR')
from scipy.optimize import least_squares
info={}
for k in('aws','neo'):
    for r in csv.DictReader(open(f'wl_{k}.csv')):info[(r['scan_id']+f"{int(r['frame_num']):03d}",r['band'])]=r
cd=np.cos(np.radians(61.31));T=(310.407861,-61.313679)
allst=[r for r in csv.DictReader(open('lsall.csv'))]
out=[]
for b in '12':
    P=[]
    for fn in glob.glob(f'wise/*-w{b}-int.fits'):
        k=re.search(r'([0-9a-z]+)-w',fn.split('wise')[1]).group(1);r=info.get((k,b))
        try:h=fits.open(fn)[0];u=fits.open(fn.replace('-int','-unc'))[0].data.astype(float)
        except Exception:continue
        if r is None or float(r['qual_frame'])<=0 or float(r['saa_sep'] or 0)<-5:continue
        P.append((float(r['mjd_obs']),h.data.astype(float),u,WCS(h.header),float(r['magzp']),fn))
    P.sort(key=lambda p:p[0]);print('band',b,len(P),P[0][1].shape)
    np.save(f'wise_w{b}.npy',np.array([(p[0],p[1],p[2],p[3].to_header_string(),p[4],p[3].wcs_world2pix(T[0],T[1],0)) for p in P],dtype=object),allow_pickle=True)
