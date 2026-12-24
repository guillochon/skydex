"""Forced NUV photometry of the giant on the GALEX tiles, checked on blank spots and catalogue stars, and the NUV of ordinary dwarfs in the same field."""
import numpy as np,pandas as pd
from astropy.io import fits;from astropy.wcs import WCS
from scipy.spatial import cKDTree
import warnings;warnings.filterwarnings('ignore')
RA,DE=177.652437,-50.616032;ZP=20.08;rg=np.random.default_rng(2);tot=[]
G=pd.read_csv('gfield.csv');G.columns='src ra de plx e ruwe g c'.split();G=G.dropna();print('gaia',len(G))
v=lambda a,b:np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
D=[]
for t in('AIS_434_sg11','AIS_436_sg96'):
    h=fits.open(f'gx/{t}-nd-int.fits.gz');I=h[0].data.astype(float);w=WCS(h[0].header);S=fits.getdata(f'gx/{t}-nd-skybg.fits.gz').astype(float);R=fits.getdata(f'gx/{t}-nd-rrhr.fits.gz').astype(float);k=R.shape[0]/I.shape[0]
    yy,xx=np.mgrid[-14:15,-14:15];rr=np.hypot(xx,yy);A=rr<=4;B=(rr>7)&(rr<=13)
    def ph(ra,de):
        x,y=w.all_world2pix(ra,de,0);xi,yi=int(round(float(x))),int(round(float(y)))
        if not(20<xi<I.shape[1]-20 and 20<yi<I.shape[0]-20):return None
        s=I[yi-14:yi+15,xi-14:xi+15];e=R[int(yi*k),int(xi*k)]
        if e<=0:return None
        an=s[B];an=an[an<np.percentile(an,97)];bg=an.mean() if len(an) else 0;return s[A].sum(),bg,S[yi,xi],e,A.sum()
    m=fits.getdata(f'gx/{t}-xd-mcat.fits.gz',1);M=pd.DataFrame({c:np.array(m[c]).astype(float) for c in('alpha_j2000','delta_j2000','NUV_MAG','NUV_MAGERR','fov_radius','NUV_ARTIFACT')});M=M[(M.NUV_MAG>0)&(M.fov_radius<.58)]
    q=M[(M.NUV_MAG<18.5)&(M.NUV_MAG>16)];ac=[]
    for r in q.itertuples():
        p=ph(r.alpha_j2000,r.delta_j2000)
        if p:ac.append(-2.5*np.log10(max(p[0]-p[1]*p[4],1e-9))+ZP-r.NUV_MAG)
    ac=np.median(ac);p=ph(RA,DE)
    if p is None:print(t,'giant lies outside the exposed part of this tile');continue
    sep=np.hypot((M.alpha_j2000-RA)*np.cos(np.radians(DE)),M.delta_j2000-DE)*3600;H=fits.getheader(f'gx/{t}-nd-int.fits.gz');fr=np.hypot((RA-H['CRVAL1'])*np.cos(np.radians(DE)),DE-H['CRVAL2'])
    def flux(p):n=p[0]*p[3];b=p[2]*p[4]*p[3];return n,b,p[3]*10**(-.4*ac)
    n,b,e=flux(p);bl=[]
    Kt=cKDTree(v(M.alpha_j2000.values,M.delta_j2000.values))
    while len(bl)<400:
        a=rg.uniform(0,2*np.pi);d=rg.uniform(.02,.12);ra,de=RA+d*np.cos(a)/np.cos(np.radians(DE)),DE+d*np.sin(a)
        if Kt.query(v(np.array([ra]),np.array([de])))[0][0]*206265<15:continue
        z=ph(ra,de)
        if z:N=flux(z);bl.append((N[0]-N[1],N[1]))
    bl=np.array(bl);off=bl[:,0].mean()
    print(t,'field radius %.2f deg'%fr,'exposure %.0f s'%p[3],'aperture corr %.2f mag (n %d)'%(ac,len(q)),'counts %.1f, sky map %.1f, blank mean excess %.1f sd %.1f'%(n,b,off,bl[:,0].std()),'nearest NUV source %.0f arcsec'%sep.min());tot.append((n,b+off,e,bl[:,0].std()))
    r,j=cKDTree(v(M.alpha_j2000.values,M.delta_j2000.values)).query(v(G.ra.values,G.de.values));q=G.assign(sep=r*206265,nuv=M.NUV_MAG.values[j],en=M.NUV_MAGERR.values[j],art=M.NUV_ARTIFACT.values[j]);q['cov']=np.hypot((G.ra-H['CRVAL1'])*np.cos(np.radians(DE)),G.de-H['CRVAL2'])<.55;q['tile']=t;D.append(q[q['cov']])
T=np.array(tot);N,Bk,E=T[:,0].sum(),T[:,1].sum(),T[:,2].sum();from scipy.stats import poisson
f=np.linspace(0,60,6001);Lk=poisson.logpmf(round(N),Bk+f);cdf=np.cumsum(np.exp(Lk-Lk.max()));cdf/=cdf[-1];up=[f[np.searchsorted(cdf,c)] for c in(.95,.99,.997)]
mag=lambda c:ZP-2.5*np.log10(c/E);print('TOTAL counts %.1f expected sky %.1f, E %.0f s; limits (95, 99, 99.7%%) NUV > %s'%(N,Bk,E,[round(mag(u),2) for u in up]))
np.savez('forced.npz',N=N,B=Bk,E=E,ZP=ZP);D=pd.concat(D);D.to_csv('nuv_dwarfs_all.csv',index=False)
