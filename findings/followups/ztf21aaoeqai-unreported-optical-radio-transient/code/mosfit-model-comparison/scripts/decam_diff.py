"""PSF-matched DECam differences at the transient position, with empty-position errors and injected stars.
usage: decam_diff.py  -> data/decam_diff.csv, out/decam_stamps.npz"""
import glob,os,csv,json,numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats as scs
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from scipy.optimize import least_squares
RA,DEC=168.66904246,-24.86673610; S=0.2637; N=1401; C=N//2
K_=['ra','dec','type','flux_g','flux_r','flux_i','flux_z','fracflux_r']
_t=[fits.open(f'data/tractor-1685m{b}.fits')[1].data for b in('247','250')]
T={k:np.concatenate([np.asarray(t[k])[t['brick_primary']] for t in _t]) for k in K_}
def tan(ra,dec):
    c=np.cos(np.radians(DEC)); return -(ra-RA)*c*3600/S+C,(dec-DEC)*3600/S+C
yy,xx=np.mgrid[:N,:N]; gra=RA-(xx-C)*S/3600/np.cos(np.radians(DEC)); gde=DEC+(yy-C)*S/3600
sx,sy=tan(T['ra'],T['dec'])
ok=(T['type']=='PSF')&(sx>25)&(sx<N-25)&(sy>25)&(sy<N-25)&(T['fracflux_r']<.05)&(np.hypot(sx-C,sy-C)>25)
def load(fn):
    H=fits.open(fn); h=[q for q in H if q.data is not None][0]; w=WCS(h.header)
    px,py=w.all_world2pix(gra.ravel(),gde.ravel(),0); D=h.data.astype(float); ny,nx=D.shape
    A=map_coordinates(D,[py,px],order=3,mode='constant',cval=np.nan).reshape(N,N)
    A[((px<3)|(px>nx-4)|(py<3)|(py>ny-4)).reshape(N,N)]=np.nan
    p=H[0].header; A-=scs(A[np.isfinite(A)],sigma=3)[1]
    return A,dict(mjd=p['MJD-OBS']+p['EXPTIME']/2/86400,exptime=p['EXPTIME'],zp=p.get('MAGZERO') or h.header['MAGZERO'],sat=h.header.get('SATURATE',4e4))
def cut(A,x,y,r): i,j=int(round(x)),int(round(y)); return A[j-r:j+r+1,i-r:i+r+1]
def moff(p,Y,X): x0,y0,a,b,q,th,be,f,c=p; X=X-x0;Y=Y-y0; u=X*np.cos(th)+Y*np.sin(th); v=-X*np.sin(th)+Y*np.cos(th); return f*(be-1)/(np.pi*a*b)*(1+(u/a)**2+(v/b)**2)**-be+c
def stars(A,m,band,fmin):
    f={'u':T['flux_g'],'g':T['flux_g'],'r':T['flux_r'],'i':T['flux_i'],'z':T['flux_z']}[band]
    o=[]
    for k in np.where(ok&(f>fmin))[0]:
        c=cut(A,sx[k],sy[k],12)
        if c.shape==(25,25) and np.isfinite(c).all() and c.max()<.6*m['sat']: o.append(k)
    return o
def psf(A,ks):
    """joint Moffat: per star centre+flux+bkg, shared shape by median"""
    G=np.mgrid[-10:11,-10:11]; P=[]
    for k in ks:
        c=cut(A,sx[k],sy[k],10); s=scs(c)[2] ; f0=c.sum()
        try:
            r=least_squares(lambda p:((moff(p,*G)-c)/s).ravel(),[0,0,3.5,3.5,0,0,3,f0,0],loss='soft_l1',bounds=([-4,-4,1,1,-1,-4,1.5,-np.inf,-np.inf],[4,4,15,15,1,4,8,np.inf,np.inf])); P.append(np.r_[r.x,k])
        except Exception: pass
    return np.array(P)
def fwhm(P): a=np.median(np.sqrt(P[:,2]*P[:,3])); b=np.median(P[:,6]); return 2*a*np.sqrt(2**(1/b)-1)
g=np.mgrid[-12:13,-12:13]
B=[np.exp(-(g[0]**2+g[1]**2)/2/s**2)*(g[1]/s)**i*(g[0]/s)**j for s,d in((.8,4),(1.8,3),(3.5,2)) for i in range(d+1) for j in range(d+1-i)]
B=[b/np.abs(b).sum() for b in B]
def match(R,A,ks,r=14):
    """kernel K minimising |R*K + c - A| near stars"""
    mask=np.zeros((N,N),bool)
    for k in ks: i,j=int(round(sx[k])),int(round(sy[k])); mask[j-r:j+r+1,i-r:i+r+1]=1
    R0=np.nan_to_num(R); M=[fftconvolve(R0,b,mode='same') for b in B]
    near=fftconvolve(np.isnan(R).astype(float),np.ones((25,25)),mode='same')>.5
    mask&=np.isfinite(A)&~near; w=1/np.sqrt(np.nanvar(A[~mask&np.isfinite(A)&(np.abs(A)<5*scs(A[np.isfinite(A)])[2])])+np.maximum(A[mask],0)/4)
    X=np.array([m[mask] for m in M]+[np.ones(mask.sum())]).T; y=A[mask]; good=np.ones(len(y),bool)
    for _ in range(4):
        c=np.linalg.lstsq(X[good]*w[good,None],y[good]*w[good],rcond=1e-6)[0]; q=(y-X@c)*w; good=np.abs(q)<6*1.48*np.median(np.abs(q))
    D=A-sum(ci*m for ci,m in zip(c,M))-c[-1]; D[near]=np.nan
    return D,sum(ci*b.sum() for ci,b in zip(c,B)),sum(ci*b for ci,b in zip(c,B))
def phot(D,p,x,y,r):
    i,j=int(round(x)),int(round(y)); c=D[j-r:j+r+1,i-r:i+r+1]
    if c.shape!=(2*r+1,)*2 or not np.isfinite(c).all(): return np.nan
    G=np.mgrid[-r:r+1,-r:r+1]; m=moff([x-i,y-j,*p,1,0],*G); M=np.c_[m.ravel(),np.ones(m.size)]; return np.linalg.lstsq(M,c.ravel(),rcond=None)[0][0]
def run(sci,ref,band,fmin=None):
    fmin=fmin or {'u':12}.get(band,8)
    A,ma=load(sci); R,mr=load(ref); ks=sorted(set(stars(A,ma,band,fmin))&set(stars(R,mr,band,fmin)))
    Pa,Pr=psf(A,ks),psf(R,ks); fa,fr=fwhm(Pa),fwhm(Pr)
    rms=(np.std(Pa[:,0]-Pr[:,0]),np.median(Pa[:,0]-Pr[:,0]),np.median(Pa[:,1]-Pr[:,1]))
    flip=fr>fa
    if flip: D,s,K=match(A,R,ks); D=-D/s; base=Pr
    else: D,s,K=match(R,A,ks); base=Pa
    p=np.median(base[:,2:7],0); p[3-1]=0 if False else p[2]
    r=int(max(5,round(1.5*max(fa,fr))))
    # flux scale: catalogue stars (g r i z) or header zero point (u)
    fl=np.array([phot(R if flip else A,p,sx[int(k)]+q0,sy[int(k)]+q1,r) for q0,q1,k in base[:,[0,1,9]]])/(s if flip else 1)
    kk=base[:,9].astype(int); cat={'g':T['flux_g'],'r':T['flux_r'],'i':T['flux_i'],'z':T['flux_z'],'u':T['flux_g']}[band][kk]*3.631
    if band=='u':
        # large-aperture flux with the header zero point, transferred to the PSF scale
        rr=np.hypot(xx,yy); tot=[]
        for k in kk:
            i,j=int(round(sx[k])),int(round(sy[k])); c=A[j-20:j+21,i-20:i+21]; G=np.hypot(*np.mgrid[-20:21,-20:21])
            tot.append(np.nansum((c-np.nanmedian(c[(G>15)]))[G<11]) if c.shape==(41,41) else np.nan)
        z=10**(-.4*(ma['zp']-23.9)); ratio=np.array(tot)*z/fl
    else: ratio=cat/fl
    sel=np.isfinite(ratio)&(fl>30*np.nanstd(D[np.isfinite(D)&(np.abs(D)<5*scs(D[np.isfinite(D)])[2])])); med=np.median(ratio[sel]); sc=1.48*np.median(abs(ratio[sel]-med))
    f=phot(D,p,C,C,r)*med
    e=[phot(D,p,a,b,r)*med for a in range(20,N-20,23) for b in range(20,N-20,23) if np.min(np.hypot(sx-a,sy-b)[T['flux_r']>.8],initial=99)>12]
    e=np.array(e); e=e[np.isfinite(e)]; es=1.4826*np.median(abs(e-np.median(e)))
    # residual at stars of similar brightness to the 2.2" neighbour -> subtraction systematics
    b=[(phot(D,p,sx[k],sy[k],r)*med,T['flux_r'][k]*3.631) for k in np.where((T['type']=='PSF')&(T['flux_r']>15)&(T['flux_r']<90)&(np.hypot(sx-C,sy-C)>20)&(T['fracflux_r']<.05))[0] if 20<sx[k]<N-20 and 20<sy[k]<N-20]
    b=np.array([q for q in b if np.isfinite(q[0])])
    # injected stars at the target position on the difference image
    G=np.mgrid[-r-2:r+3,-r-2:r+3]; D2=D.copy(); inj=20*es; D2[C-r-2:C+r+3,C-r-2:C+r+3]+=moff([0,0,*p,inj/med,0],*G); rec=phot(D2,p,C,C,r)*med-f
    o=dict(mjd=ma['mjd'],band=band,flux=f,err_empty=es,n_empty=len(e),empty_med=np.median(e),neigh_resid_med=np.median(b[:,0]) if len(b) else np.nan,neigh_resid_mad=1.48*np.median(abs(b[:,0]-np.median(b[:,0]))) if len(b) else np.nan,n_neigh=len(b),fwhm_sci=fa*S,fwhm_ref=fr*S,n_star=int(sel.sum()),scale_scatter=sc/med,inj_recovered=rec/inj,shift=np.hypot(rms[1],rms[2])*S,sci=os.path.basename(sci),ref=os.path.basename(ref))
    st=[Z[C-40:C+41,C-40:C+41] for Z in(A,R,D)]
    return o,st,(kk,fl*med)
if __name__=='__main__':
    q=lambda s:sorted(glob.glob(f'data/decam/c4d_{s}*'))
    refs={'u':q('180504'),'i':q('200207')+q('140311_045808'),'g':q('190213'),'r':q('180505'),'z':q('190127')}
    rows=[];sav={}
    for f in q('2'):
        if f in refs['i'] or not any(x in f for x in('210225','210405_015057')): continue
        b=f.split('_ooi_')[1][0]
        for ref in refs.get(b,[]):
            try: o,st,_=run(f,ref,b); rows.append(o); sav[f'{o["sci"]}|{o["ref"]}']=np.array(st); print({k:(round(float(v),3) if isinstance(v,(float,np.floating)) else v) for k,v in o.items()},flush=True)
            except Exception as ex: print(f,ref,'ERR',repr(ex)[:200],flush=True)
    w=csv.DictWriter(open('data/decam_diff.csv','w',newline=''),rows[0]); w.writeheader(); w.writerows(rows); np.savez_compressed('out/decam_stamps.npz',**sav)
