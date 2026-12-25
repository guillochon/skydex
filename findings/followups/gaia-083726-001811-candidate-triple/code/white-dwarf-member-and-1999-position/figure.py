import numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
import spectrum_fit as wd,photometry_fit as ph
from scipy.ndimage import gaussian_filter1d
D=np.load('desi.npz');wd.AIR=False
c,y,sg,best,M,x,ok=wd.run(D['wB'],D['fB'],np.where(D['mB']==0,D['iB'],0),'DESI')
mw,mf=ph.S[8500,8.0];g=np.arange(3600,5800,1.);t=np.interp(c,g*(1+32.6/299792),gaussian_filter1d(np.interp(g,mw,mf),1.5));t/=np.median(t)
j=best[3];A=np.array([M[j],M[j]*x,t,t*x]).T;q=np.linalg.lstsq((A/sg[:,None])[ok],(y/sg)[ok],rcond=None)[0]
f,a=plt.subplots(1,2,figsize=(12,4.6),gridspec_kw=dict(width_ratios=[1,1.9]),layout='constrained')
S={'1999.2':(-.255,-.714,.016,.013),'2000.3':(-.214,-.682,.06,.065),'2000.9':(-.247,-.694,.016,.014)}
for (k,v),m,co in zip(S.items(),'os^',['#2a6fbb','#7a4fa3','#1b8a6b']):a[0].errorbar(v[0],v[1],xerr=v[2],yerr=v[3],fmt=m,c=co,ms=7,label='SDSS '+k)
a[0].plot(-.2486,-.7436,'*',c='k',ms=14,label='Gaia 2017.5');a[0].plot([-.166,-.171,-.174],[-1.287,-1.253,-1.236],'x',c='#c0392b',ms=9,mew=2,label='Expected 1999-2000 if B\nwere a fixed background star')
a[0].set(xlabel='B minus A, east (arcsec)',ylabel='B minus A, north (arcsec)',xlim=(-.05,-.45),ylim=(-1.4,-.55),title='B stayed with A for 18 years');a[0].legend(fontsize=8,loc='center right',bbox_to_anchor=(1,.42))
a[1].plot(c,y,c='.65',lw=.8,label='DESI, A+B');a[1].plot(c,A@q,c='#c0392b',lw=1.2,label='Sum');a[1].plot(c,A[:,2:]@q[2:],c='#2a6fbb',lw=1.5,label='White dwarf, 8500 K, log g = 8');a[1].plot(c,A[:,:2]@q[:2],c='#d98c1f',lw=1,label='M dwarf (another DESI star)')
for l,n in [(4862.7,'Hβ'),(4341.7,'Hγ'),(4102.9,'Hδ')]:a[1].text(l,ax_y:=np.nanpercentile(y,99.7)*1.02,n,ha='center')
a[1].set(xlabel='Wavelength (Å)',ylabel='Flux (10$^{-17}$ erg/s/cm²/Å)',ylim=(0,7.4),title='B is a hydrogen white dwarf');a[1].legend(fontsize=8,loc='upper left')
plt.savefig('fig.png',dpi=95)
