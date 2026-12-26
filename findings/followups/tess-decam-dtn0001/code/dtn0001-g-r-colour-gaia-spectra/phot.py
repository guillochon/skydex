"""PSF + aperture photometry on one CCD region around DTN0001. usage: phot.py frame"""
import sys,numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.nddata import NDData
from astropy.stats import sigma_clipped_stats as scs
from scipy.spatial import cKDTree
import sep
from photutils.psf import EPSFBuilder,extract_stars,PSFPhotometry,SourceGrouper
from photutils.background import LocalBackground,MMMBackground
from photutils.aperture import CircularAperture,CircularAnnulus,aperture_photometry
F=dict( # file,mask,hdu image,hdu mask,ra,dec,cat   positions: published DECam astrometry
 g18=('g18c','g18m',1,43,213.5073921,-56.6873978,'f18'),r18=('r18c','r18m',1,43,213.5073870,-56.6873902,'f18'),
 Y18=('Y18c','Y18m',1,50,213.481733,-56.725544,'f18'),
 r13a=('r13a','r13am',1,1,207.1138172,-53.7384958,'f13'),r13b=('r13b','r13bm',1,1,207.1137751,-53.7384870,'f13'),
 r19a=('r19a','r19am',1,1,218.995209,-58.073072,'f19'),r19b=('r19b','r19bm',1,1,218.995200,-58.073157,'f19'),r19c=('r19c','r19cm',1,1,218.995127,-58.073170,'f19'))
INJ={}
GR=[(213.507286851,-56.688090272)]
EXTRA=dict(g18g=GR,r18g=GR,Y18g=[(213.4809865084,-56.725483568)])
def load(f):
    a,m,i,j,ra,de,cat=F[f]
    h=fits.open(f'raw/{a}.fits.fz');im=h[i].data.astype(float);hd=h[i].header;w=WCS(hd)
    dq=fits.open(f'raw/{m}.fits.fz')[j].data
    return im,dq,w,h[0].header,hd,ra,de,cat
def main(f,half=700,inj=None):
    im,dq,w,h0,hd,ra,de,cat=load(f)
    x0,y0=w.all_world2pix(ra,de,0);xi,yi=int(x0),int(y0)
    xa,xb=max(0,xi-half),min(im.shape[1],xi+half);ya,yb=max(0,yi-half),min(im.shape[0],yi+half)
    s=im[ya:yb,xa:xb].copy();q=dq[ya:yb,xa:xb]!=0
    if inj is not None:
        from photutils.psf import ImagePSF
        z=np.load(f'epsf_{f}.npz');E=ImagePSF(z['data'],oversampling=int(z['os']));g0=float(z['gain']);rg=np.random.default_rng(inj)
        pos=np.load(f'injpos_{inj}.npy');px,py=w.all_world2pix(pos[:,0],pos[:,1],0);px-=xa;py-=ya
        for u_,v_ in zip(px,py):
            c,e=int(round(u_)),int(round(v_));yy,xx=np.mgrid[e-12:e+13,c-12:c+13]
            m=E.evaluate(xx,yy,float(z['inj']),u_,v_);s[e-12:e+13,c-12:c+13]+=rg.poisson(np.clip(m,0,None)*g0)/g0
    b=sep.Background(np.ascontiguousarray(s),mask=q,bw=64,bh=64);d=s-b.back();rms=b.globalrms
    gain=float(np.nanmean([hd.get('GAINA',4.),hd.get('GAINB',4.)]));
    if f.startswith('x'):gain=4.
    o=sep.extract(np.ascontiguousarray(d),2.5,err=rms,minarea=4,deblend_nthresh=64,deblend_cont=1e-4,mask=q)
    t=Table.read(f'gaia_{cat}.fits');ep=2016.0;yr=float(h0['DATE-OBS'][:4])+(float(h0['DATE-OBS'][5:7])-.5)/12
    pr=np.nan_to_num(np.ma.filled(t['pmra'],0.));pd=np.nan_to_num(np.ma.filled(t['pmdec'],0.))
    gx,gy=w.all_world2pix(np.array(t['ra'])+pr*(yr-ep)/3.6e6/np.cos(np.radians(de)),np.array(t['dec'])+pd*(yr-ep)/3.6e6,0);gx-=xa;gy-=ya
    # half-light seeing from bright isolated stars
    tr=cKDTree(np.c_[o['x'],o['y']]);nb=np.array([len(z) for z in tr.query_ball_point(np.c_[o['x'],o['y']],9)])
    pk=o['peak'];ok=(nb==1)&(o['flag']==0)&(pk>100*rms/2)&(pk<.5*np.nanpercentile(pk,99.9))&(o['x']>30)&(o['y']>30)&(o['x']<s.shape[1]-30)&(o['y']<s.shape[0]-30)
    rh,_=sep.flux_radius(np.ascontiguousarray(d),o['x'][ok],o['y'][ok],np.full(ok.sum(),8.),.5);rh0=np.median(rh);fw=2*rh0
    good=np.where(ok)[0][abs(rh-rh0)<.12*rh0];good=good[np.argsort(-pk[good])][:120]
    good=[g for g in good if not q[int(o['y'][g])-9:int(o['y'][g])+10,int(o['x'][g])-9:int(o['x'][g])+10].any()]
    st=extract_stars(NDData(d),Table(dict(x=o['x'][good],y=o['y'][good])),size=21)
    epsf,_=EPSFBuilder(oversampling=2,maxiters=8,progress_bar=False)(st)
    if inj is None: np.savez(f'epsf_{f}.npz',data=epsf.data,os=2,gain=gain,inj=INJ.get(f,0))
    # source list: detections, plus target
    tx,ty=x0-xa,y0-ya
    X=np.r_[o['x'],tx];Y=np.r_[o['y'],ty];fl=np.r_[o['flux'],1000.]
    i=np.hypot(o['x']-tx,o['y']-ty).argmin();sepT=np.hypot(o['x'][i]-tx,o['y'][i]-ty)
    if sepT<2: X=X[:-1];Y=Y[:-1];fl=fl[:-1]
    if inj is None and f in EXTRA:   # static DECaPS stars close to the target that the detection step may have merged
        ex,ey=w.all_world2pix(*np.array(EXTRA[f]).T,0);ex=ex-xa;ey=ey-ya
        for u_,v_ in zip(ex,ey):
            if np.hypot(X-u_,Y-v_).min()>3.5: X=np.r_[X,u_];Y=np.r_[Y,v_];fl=np.r_[fl,200.];print('added static star',np.hypot(u_-tx,v_-ty)*.2623)
    err=np.sqrt(rms**2+np.clip(d,0,None)/gain)
    fr=int(2*round(1.1*fw/2)+1);fr=max(fr,5)
    ph=PSFPhotometry(epsf,(fr,fr),grouper=SourceGrouper(1.3*fw),aperture_radius=fw,xy_bounds=1.0)
    r=ph(d,error=err,mask=q,init_params=Table(dict(x=X,y=Y,flux=fl)))
    res=d-ph.make_model_image(d.shape,psf_shape=(21,21))
    # second local background from the residual image, and apertures on neighbour-subtracted image
    xf,yf=np.array(r['x_fit']),np.array(r['y_fit']);ff=np.array(r['flux_fit'])
    cln=np.full((3,len(X)),np.nan);sk=np.full(len(X),np.nan)
    yy,xx=np.mgrid[-18:19,-18:19]
    for k in range(len(X)):
        if not np.isfinite(xf[k]+yf[k]): continue
        cx,cy=int(round(xf[k])),int(round(yf[k]))
        if cx<18 or cy<18 or cx>=d.shape[1]-18 or cy>=d.shape[0]-18 or not ff[k]>0: continue
        sl=np.s_[cy-18:cy+19,cx-18:cx+19];rr=np.hypot(xx+cx-xf[k],yy+cy-yf[k]);an=(rr>2.5*fw)&(rr<17)&~q[sl]
        sk[k]=scs(res[sl][an],sigma=2.5)[1]
        own=epsf.evaluate(xx+cx,yy+cy,ff[k],xf[k],yf[k])
        st_=res[sl]+own-sk[k]
        for z,a in enumerate((.6,.8,1.1)): cln[z,k]=aperture_photometry(st_,CircularAperture((18+xf[k]-cx,18+yf[k]-cy),a*fw))['aperture_sum'][0]
    psfarea=1/np.sum(epsf.evaluate(xx,yy,1.,0.,0.)**2)
    fc=ff-sk*psfarea   # sky-residual correction for a PSF fit with fixed background (noise-equivalent area)
    gt=cKDTree(np.c_[gx,gy]);xq,yq=np.nan_to_num(xf,nan=-99),np.nan_to_num(yf,nan=-99);dd,ii=gt.query(np.c_[xq,yq]);dx=np.median((gx[ii]-xf)[dd<1.5]);dy=np.median((gy[ii]-yf)[dd<1.5])
    dd,ii=gt.query(np.c_[xq+dx,yq+dy]);mt=dd<1.5
    T=Table(dict(x=xf+xa,y=yf+ya,flux=ff,flux_sky=fc,eflux=np.array(r['flux_err']),ap06=cln[0],ap08=cln[1],ap11=cln[2],qfit=np.array(r['qfit']),flags=np.array(r['flags']),group=np.array(r['group_size'])))
    T['source_id']=np.where(mt,np.array(t['source_id'])[ii],0);T['G']=np.where(mt,np.array(t['phot_g_mean_mag'])[ii],np.nan);T['bprp']=np.where(mt,np.ma.filled(t['bp_rp'],np.nan)[ii],np.nan)
    T['peak']=np.array([d[int(np.clip(round(v),0,d.shape[0]-1)),int(np.clip(round(u_),0,d.shape[1]-1))] if np.isfinite(u_+v) else np.nan for u_,v in zip(xf,yf)])
    dt=np.hypot(xf+dx-tx,yf+dy-ty);k=np.nanargmin(dt);T['target']=False;T['target'][k]=True;T['dtar']=dt
    T.meta.update(fwhm=fw*.2623,rms=rms,gain=gain,exptime=h0['EXPTIME'],dx=dx,dy=dy,frame=f)
    inj is None and T.write(f'phot_{f}.fits',overwrite=True);c=np.s_[int(ty)-40:int(ty)+41,int(tx)-40:int(tx)+41];inj is None and np.savez(f'stamp_{f}.npz',d=d[c],res=res[c],rms=rms)
    if inj is not None:
        d_,j_=cKDTree(np.c_[np.nan_to_num(xf,nan=-99),np.nan_to_num(yf,nan=-99)]).query(np.c_[px,py]);J=T[j_];J['dinj']=d_;J.write(f'inj_{f}_{inj}.fits',overwrite=True);return
    a=T[k];n=np.sort(dt)[1]*.2623
    print(f,'fwhm%.2f" rms%.1f gain%.2f npsf%d nsrc%d'%(fw*.2623,rms,gain,len(good),len(T)),'target sep%.2fpx flux%.0f+-%.0f skycorr%.0f ap%s q%.3f neighbour%.1f" -2.5log=%.3f'%(dt[k],a['flux'],a['eflux'],a['flux_sky'],np.round([a['ap06'],a['ap08'],a['ap11']]),a['qfit'],n,-2.5*np.log10(a['flux'])),flush=True)
if __name__=='__main__': main(sys.argv[1],inj=int(sys.argv[2]) if len(sys.argv)>2 else None)
