"""PSF photometry on ZTF difference-image cutouts at the transient, with blank positions and field galaxies/stars as controls."""
import glob,os,csv,numpy as np,pandas as pd,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS;from scipy.ndimage import shift;from scipy.optimize import least_squares
ra,de=359.739021,18.215496;c=np.cos(np.radians(de))
meta={(l['filefracday']+'_'+l['filtercode']):l for l in csv.DictReader(open('raw/ztfmeta.csv'))}
sd=pd.read_csv('raw/sdss.csv',comment='#');gal=sd[(sd.type==3)&(sd.r.between(18.5,20.8))]
rg=np.random.default_rng(2);bl=[(a,b) for a,b in rg.uniform(-110,110,(160,2)) if min(np.hypot((sd.ra-ra)*c*3600-a,(sd.dec-de)*3600-b))>8]
P=[(ra,de)]+list(zip(gal.ra,gal.dec))+[(ra+a/3600/c,de+b/3600) for a,b in bl];ng=len(gal);rows=[];cen=[]
for f in sorted(glob.glob('ztf/*_scimrefdiffimg.fits')):
    k=os.path.basename(f).replace('_scimrefdiffimg.fits','');g=f.replace('scimrefdiffimg','diffimgpsf')
    if not os.path.exists(g):continue
    try:
        h=[x for x in fits.open(f) if x.data is not None][0];im=h.data.astype(float);psf=fits.open(g)[0].data.astype(float);w=WCS(h.header)
    except Exception as e:print(k,e);continue
    zp=h.header.get('MAGZP');n=psf.shape[0]//2;psf/=psf.sum();o=[]
    for r,d in P:
        x,y=[float(q) for q in w.all_world2pix(r,d,0)];ix,iy=round(x),round(y);H=6
        s=im[iy-H:iy+H+1,ix-H:ix+H+1]
        if min(ix,iy)<H or s.shape!=(13,13) or not np.isfinite(s).all():o.append(np.nan);continue
        q=shift(psf,(y-iy,x-ix),order=3)[n-H:n+H+1,n-H:n+H+1]
        yy,xx=np.mgrid[-H:H+1,-H:H+1];m=np.hypot(xx,yy)<=5;A=np.c_[q[m],np.ones(m.sum())];o.append(np.linalg.lstsq(A,s[m],rcond=None)[0][0])
    o=np.array(o)*10**(-.4*(zp-23.9));B=o[1+ng:];e=1.4826*np.nanmedian(abs(B-np.nanmedian(B)))
    t=float(meta[k]['obsjd'])-2400000.5;rows.append((t,k[-2:],o[0],e,1.4826*np.nanmedian(abs(o[1:1+ng])),float(meta[k]['seeing']),float(meta[k]['maglimit'])))
    if o[0]>5*e and 58870<t<58900:
        x,y=[float(q) for q in w.all_world2pix(ra,de,0)];ix,iy=round(x),round(y);H=6;s=im[iy-H:iy+H+1,ix-H:ix+H+1]
        def fit(s,x0,y0):
            return least_squares(lambda p:(p[0]*shift(psf,(p[2],p[1]),order=3)[n-H:n+H+1,n-H:n+H+1]+p[3]-s).ravel(),[np.clip(s,0,None).sum(),x0,y0,0],x_scale=[abs(s).sum()+1,.1,.1,1]).x
        p=fit(s,x-ix,y-iy);rr,dd=w.all_pix2world(ix+p[1],iy+p[2],0);E=[]
        for (a,b) in bl[:40]: # same-flux injections
            u,v=[float(q) for q in w.all_world2pix(ra+a/3600/c,de+b/3600,0)];iu,iv=round(u),round(v);s2=im[iv-H:iv+H+1,iu-H:iu+H+1]
            if s2.shape!=(13,13) or not np.isfinite(s2).all():continue
            q=fit(s2+p[0]*shift(psf,(v-iv,u-iu),order=3)[n-H:n+H+1,n-H:n+H+1],u-iu,v-iv);E.append((q[1]-(u-iu),q[2]-(v-iv)))
        E=np.array(E)*1.012;s1=1.4826*np.median(abs(E),0);cen.append((t,k[-2:],float((rr-359.739042)*c*3600),float((dd-18.215512)*3600),*s1))
d=pd.DataFrame(rows,columns='mjd f uJy e galsd see lim'.split()).sort_values('mjd');d.to_csv('raw/ztf_diff.csv',index=False)
print(len(d));print(d[(d.mjd>58840)&(d.mjd<58990)].round(2).to_string())
pre=d[d.mjd<58860];print(pre.groupby('f').apply(lambda q:pd.Series(dict(n=len(q),mean=np.average(q.uJy,weights=q.e**-2),e=(q.e**-2).sum()**-.5,chi2=(((q.uJy-np.average(q.uJy,weights=q.e**-2))/q.e)**2).mean()))))
C=np.array([[x[2],x[3],x[4],x[5]] for x in cen]);print(pd.DataFrame(cen,columns='mjd f dE dN sE sN'.split()).round(3).to_string())
for i,l in((0,'E'),(1,'N')):
    wt=C[:,2+i]**-2;m=(C[:,i]*wt).sum()/wt.sum();print(l,'mean %.3f +- %.3f chi2/dof %.2f'%(m,wt.sum()**-.5,(((C[:,i]-m)**2*wt).sum())/(len(C)-1)))
