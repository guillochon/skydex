import json,glob,numpy as np,pandas as pd,sys,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS
from scipy.ndimage import shift,map_coordinates
from scipy.optimize import minimize
A=(150.323067,2.449178);B=(150.323035,2.448953); C=np.cos(np.radians(2.449))
al={str(x['attributes']['properties']['lsst_diaSource_diaSourceId']):x['attributes'] for x in json.load(open('antares.json'))['data']}
def load(t='Difference'):
    o=[]
    for f in glob.glob(f'stamps/*_{t}.fits'):
        i=f.replace('\\','/').split('/')[-1].split('_')[0]; h=fits.open(f); w=WCS(h[0].header)
        a=al[i]; p=a['properties']; psf=np.nan_to_num(h[3].data.astype(float)); 
        o.append(dict(id=i,mjd=a['mjd'],band=p['ant_passband'],im=h[0].data.astype(float),var=h[1].data.astype(float),mask=h[2].data,psf=psf/psf.sum(),w=w,p=p))
    return sorted(o,key=lambda x:x['mjd'])
def psfat(s,x,y):  # psf stamp sampled so that its centre falls at x,y
    n=s['im'].shape[0]; yy,xx=np.mgrid[:n,:s['im'].shape[1]]; c=(np.array(s['psf'].shape)-1)/2
    return map_coordinates(s['psf'],[yy-y+c[0],xx-x+c[1]],order=3,mode='constant')
def pix(s,ra,dec): return [float(v) for v in s['w'].wcs_world2pix(ra,dec,0)]
if __name__=='__main__':
    S=load(); print(len(S)); 
    for s in S[:3]+S[-3:]:
        q=s['psf'];yy,xx=np.mgrid[:q.shape[0],:q.shape[1]];print(s['band'],round((q*xx).sum(),3),round((q*yy).sum(),3),'fwhm',round(2.355*np.sqrt(((q*(xx-20)**2).sum()+(q*(yy-20)**2).sum())/2)*.2,2),1/np.sqrt((q**2).sum()*4*np.pi)*2.355*.2,np.isnan(s['im']).sum(),np.median(np.sqrt(s['var'])),s['mask'].max(),s['p']['lsst_diaSource_psfFlux'])
