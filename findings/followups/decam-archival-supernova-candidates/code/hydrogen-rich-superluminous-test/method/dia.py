"""PSF-matched image subtraction at the transient position. Errors come from the same fit at blank positions."""
import glob,os,sys,csv,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from astropy.stats import sigma_clipped_stats as scs
from scipy.ndimage import map_coordinates; from scipy.signal import fftconvolve; from scipy.optimize import least_squares
RA,DEC=60.090765,-17.409656; S=0.2637; N=1601; C=N//2
T=pd.read_csv('raw/stars.csv')
def tan(ra,dec): c=np.cos(np.radians(DEC)); return -(ra-RA)*c*3600/S+C,(dec-DEC)*3600/S+C
yy,xx=np.mgrid[:N,:N]; gra=RA-(xx-C)*S/3600/np.cos(np.radians(DEC)); gde=DEC+(yy-C)*S/3600
sx,sy=[np.array(v) for v in tan(T.ra,T.dec)]; ty=T.type.str.strip().values
inn=(sx>25)&(sx<N-25)&(sy>25)&(sy<N-25)
ok=(ty=='PSF')&inn&(T.fracflux_r<.05).values&(np.hypot(sx-C,sy-C)>25)
def grid(D,w,zp):
    px,py=w.all_world2pix(gra.ravel()[::1],gde.ravel(),0); ny,nx=D.shape
    A=map_coordinates(D,[py,px],order=3 if np.isfinite(D).all() else 1,mode='constant',cval=np.nan).reshape(N,N)
    A[((px<3)|(px>nx-4)|(py<3)|(py>ny-4)).reshape(N,N)]=np.nan
    A-=scs(A[np.isfinite(A)][::7],sigma=3)[1]; return A*10**(-.4*(zp-22.5))
def load(fn):
    import pickle
    c='cache/'+os.path.basename(fn)+'.pkl'
    if os.path.exists(c): return pickle.load(open(c,'rb'))
    A,m=load_(fn); A=A.astype('f4'); pickle.dump((A,m),open(c+str(os.getpid()),'wb')); os.replace(c+str(os.getpid()),c); return A,m
def load_(fn):
    H=fits.open(fn); h=[q for q in H if q.data is not None][0]; D=h.data.astype(float); w=WCS(h.header); p=H[0].header
    if 'ps1x' in fn:
        hd=h.header.copy(); w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[hd['CRVAL1'],hd['CRVAL2']]; w.wcs.crpix=[hd['CRPIX1'],hd['CRPIX2']]; w.wcs.cdelt=[-hd['CDELT1'],hd['CDELT2']]
        x0,_=w.all_world2pix(RA,DEC,0); x0=int(x0); a=max(0,x0-900); D=D[:,a:x0+900]; w.wcs.crpix=[hd['CRPIX1']-a,hd['CRPIX2']]
        zp=hd['FPA.ZP']+2.5*np.log10(hd['EXPTIME']); mjd=hd['MJD-OBS']+hd['EXPTIME']/2/86400; sat=hd.get('CELL.SATURATION',4e4)*.8
        nan=~np.isfinite(D); D[nan]=np.nan
        # interpolate small gaps with order-1; keep NaN elsewhere
    else:
        zp=p.get('MAGZERO') or h.header['MAGZERO']; mjd=p['MJD-OBS']+p['EXPTIME']/2/86400; sat=h.header.get('SATURATE',p.get('SATURATE',4e4))
        dq=fn.replace('_ooi_','_ood_')
        if os.path.exists(dq):
            q=[z for z in fits.open(dq) if z.data is not None][0].data
            # interpolate over masked pixels from neighbours for the resampling, then blank the resampled pixels near them
            bad=q>0; D0=np.where(bad,0,D); k=np.ones((5,5)); D=np.where(bad,fftconvolve(D0,k,'same')/np.maximum(fftconvolve((~bad).astype(float),k,'same'),1),D)
            A=grid(D,w,zp); px,py=w.all_world2pix(gra.ravel(),gde.ravel(),0); m=map_coordinates(bad.astype('f4'),[py,px],order=1,mode='constant').reshape(N,N)>.4; A[m]=np.nan
            return A,dict(mjd=mjd,sat=sat*10**(-.4*(zp-22.5)),fwhm=p.get('FWHM',h.header.get('FWHM')))
    return grid(D,w,zp),dict(mjd=mjd,sat=sat*10**(-.4*(zp-22.5)))
def cut(A,x,y,r): i,j=int(round(x)),int(round(y)); return A[j-r:j+r+1,i-r:i+r+1]
def moff(p,Y,X): x0,y0,a,b,q,th,be,f,c=p; X=X-x0;Y=Y-y0; u=X*np.cos(th)+Y*np.sin(th); v=-X*np.sin(th)+Y*np.cos(th); return f*(be-1)/(np.pi*a*b)*(1+(u/a)**2+(v/b)**2)**-be+c
def stars(A,m,band,fmin,fmax=1e9):
    f=T['flux_'+band].values; o=[]
    for k in np.where(ok&(f>fmin)&(f<fmax))[0]:
        c=cut(A,sx[k],sy[k],10)
        if c.shape==(21,21) and np.isfinite(c).mean()>.97 and np.isfinite(c[7:14,7:14]).all() and np.nanmax(c)<.6*m['sat']: o.append(k)
    return o
G10=np.mgrid[-10:11,-10:11]
def psf(A,ks):
    P=[]
    for k in ks:
        c=cut(A,sx[k],sy[k],10); g=np.isfinite(c); s=scs(c[g])[2]
        try: r=least_squares(lambda p:((moff(p,*G10)-c)[g]/s),[0,0,3.,3.,0,0,3,max(c[g].sum(),1),0],loss='soft_l1',bounds=([-4,-4,1,1,-1,-4,1.5,-np.inf,-np.inf],[4,4,15,15,1,4,8,np.inf,np.inf]),max_nfev=60); P.append(np.r_[r.x,k])
        except Exception: pass
    return np.array(P)
def fwhm(P): a=np.median(np.sqrt(P[:,2]*P[:,3])); b=np.median(P[:,6]); return 2*a*np.sqrt(2**(1/b)-1)
g=np.mgrid[-12:13,-12:13]
B=[np.exp(-(g[0]**2+g[1]**2)/2/s**2)*(g[1]/s)**i*(g[0]/s)**j for s,d in((.8,4),(1.8,3),(3.5,2)) for i in range(d+1) for j in range(d+1-i)]; B=[b/np.abs(b).sum() for b in B]
def match(R,A,ks,r=13):
    mask=np.zeros((N,N),bool)
    for k in ks: i,j=int(round(sx[k])),int(round(sy[k])); mask[j-r:j+r+1,i-r:i+r+1]=1
    R0=np.nan_to_num(R); M=[fftconvolve(R0,b,mode='same') for b in B]; near=fftconvolve(np.isnan(R).astype('f4'),np.ones((9,9)),mode='same')>.5
    mask&=np.isfinite(A)&~near; bl=A[np.isfinite(A)][::11]; sg=scs(bl)[2]; w=1/np.sqrt(sg**2+(.01*np.maximum(A[mask],0))**2+np.maximum(A[mask],0)*sg**2/20)
    X=np.array([m[mask] for m in M]+[np.ones(mask.sum())]).T; y=A[mask]; good=np.ones(len(y),bool)
    for _ in range(4):
        c=np.linalg.lstsq(X[good]*w[good,None],y[good]*w[good],rcond=1e-6)[0]; q=(y-X@c)*w; good=np.abs(q)<5*1.48*np.median(np.abs(q))
    D=A-sum(ci*m for ci,m in zip(c,M))-c[-1]; D[near]=np.nan
    return D,sum(ci*b.sum() for ci,b in zip(c,B))
def phot(D,p,x,y,r,full=False):
    i,j=int(round(x)),int(round(y)); c=D[j-r:j+r+1,i-r:i+r+1]
    if c.shape!=(2*r+1,)*2: return np.nan
    f=np.isfinite(c)
    if f.mean()<.9 or not f[r-1:r+2,r-1:r+2].all(): return np.nan
    G=np.mgrid[-r:r+1,-r:r+1]; m=moff([x-i,y-j,*p,1,0],*G); M=np.c_[m[f],np.ones(f.sum())]; return np.linalg.lstsq(M,c[f],rcond=None)[0][0]
gx=(ty!='PSF')&inn&(T.flux_r>10).values&(T.flux_r<60).values&(np.hypot(sx-C,sy-C)>30)   # galaxies like the host: controls for bad subtraction
def run(A,ma,R,mr,band,fmin=5.,pos=(0.,0.)):
    ks=sorted(set(stars(A,ma,band,fmin))&set(stars(R,mr,band,fmin))); Pa,Pr=psf(A,ks),psf(R,ks); fa,fr=fwhm(Pa),fwhm(Pr)
    sh=np.median(Pa[:,:2]-Pr[:,:2],0); flip=fr>fa
    if flip: D,s=match(A,R,ks); D=-D/s; base=Pr
    else: D,s=match(R,A,ks); base=Pa
    p=np.median(base[:,2:7],0); p[2:4]=0; r=int(max(5,round(1.4*max(fa,fr)))); dx,dy=np.median(base[:,:2],0)
    X0,Y0=C-pos[0]/S+dx,C+pos[1]/S+dy
    fl=np.array([phot(R if flip else A,p,sx[int(k)]+q0,sy[int(k)]+q1,r) for q0,q1,k in base[:,[0,1,9]]])/(s if flip else 1); kk=base[:,9].astype(int); cat=T['flux_'+band].values[kk]
    ratio=cat/fl; med=np.nanmedian(ratio); sc=1.48*np.nanmedian(abs(ratio/med-1)); f=phot(D,p,X0,Y0,r)*med
    e=np.array([phot(D,p,a,b,r)*med for a in range(25,N-25,29) for b in range(25,N-25,29) if np.min(np.hypot(sx-a,sy-b)[inn],initial=99)>9]); e=e[np.isfinite(e)]; es=1.4826*np.median(abs(e-np.median(e)))
    q=np.array([[phot(D,p,sx[k]+dx,sy[k]+dy,r)*med,phot(D,p,sx[k]+dx+.94,sy[k]+dy-6.96,r)*med] for k in np.where(gx)[0]]); q=q[np.isfinite(q).all(1)]
    gs=[1.4826*np.median(abs(q[:,i]-np.median(q[:,i]))) if len(q)>5 else np.nan for i in(0,1)]; gm=np.median(q,0) if len(q)>5 else [np.nan]*2
    D2=D.copy(); G=np.mgrid[-r-3:r+4,-r-3:r+4]; i,j=int(round(X0)),int(round(Y0)); D2[j-r-3:j+r+4,i-r-3:i+r+4]+=moff([X0-i,Y0-j,*p,3/med,0],*G); inj=(phot(D2,p,X0,Y0,r)*med-f)/3
    return dict(mjd=ma['mjd'],band=band,flux=f,err=es,err_gal=gs[1],med_gal=gm[1],n_gal=len(q),fwhm=fa*S,fwhm_ref=fr*S,nstar=len(ks),scat=sc,inj=inj),D*med,(p,dx,dy,r,med)
def stack(fs,band,weights=None):
    """inverse-variance mean of registered frames, scaled to the catalogue by their own stars"""
    O=[];mj=[];sat=[]
    for f in fs:
        A,m=load(f); ks=stars(A,m,band,5)
        if len(ks)<5 or not np.isfinite(A[C-5:C+6,C-5:C+6]).all(): continue
        fl=np.array([np.nansum(cut(A,sx[k],sy[k],10)-np.nanmedian(cut(A,sx[k],sy[k],10)[[0,-1]])) for k in ks]); s=np.nanmedian(T['flux_'+band].values[ks]/fl); O.append((A*s,1/(scs(A[np.isfinite(A)][::11])[2]*s)**2)); mj.append(m['mjd']); sat.append(m['sat']*s)
    if not O: return None,None
    a=np.array([o[0] for o in O]); w=np.array([o[1] for o in O])[:,None,None]*np.isfinite(a); 
    if len(a)>=5: md=np.nanmedian(a,0); sg=1/np.sqrt(np.max(w,(1,2),keepdims=True)); w=w*(abs(a-md)<6*sg+.15*abs(md))
    A=np.nansum(np.nan_to_num(a)*w,0)/w.sum(0); A[w.sum(0)==0]=np.nan; return A,dict(mjd=float(np.mean(mj)),sat=min(sat),n=len(O))
