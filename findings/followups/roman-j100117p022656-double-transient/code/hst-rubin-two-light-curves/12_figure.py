import numpy as np,pickle,glob,sys,warnings;warnings.filterwarnings('ignore')
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from astropy.io import fits;from astropy.wcs import WCS;from scipy.ndimage import map_coordinates
from scipy.interpolate import griddata
import pandas as pd
P={'A':(150.323067,2.449178),'B':(150.323035,2.448953)};R0,D0=150.32308,2.44910;cd=np.cos(np.radians(D0))
F=2.4;n=161;g=np.linspace(-F/2,F/2,n);E,NN=np.meshgrid(g[::-1],g);RA=R0+E/3600/cd;DE=D0+NN/3600
def roman(day):
    s=[]
    for f in sorted(glob.glob('rom/*f062.pkl')):
        o=pickle.load(open(f,'rb'))
        if not o['start'].startswith(day):continue
        im=o['data']*o['conv']*o['area']*1e15;im=im-np.nanmedian(im);x,y=(o['ra']-R0)*3600*cd,(o['dec']-D0)*3600;m=(abs(x)<2)&(abs(y)<2);s.append(griddata((x[m],y[m]),im[m],(E,NN),method='linear'))
    return np.median(s,0)*(.05/.11)**2
H=fits.open('cut_jfq8on010_drc.fits');h=H[0].header;w=WCS(h);zp=-2.5*np.log10(h['PHOTFLAM'])-5*np.log10(h['PHOTPLAM'])-2.408;him=H[0].data*10**(-.4*(zp-31.4))
# Roman astrometry is the reference; HST frame offset (+0.048",-0.037") measured on A and B
X,Y=w.wcs_world2pix((RA+.048/3600).ravel(),(DE-.037/3600).ravel(),0);hst=map_coordinates(him,[Y,X],order=1).reshape(E.shape)
CA,CB='#c2410c','#1d4ed8'
fig=plt.figure(figsize=(13,7.6));G=fig.add_gridspec(2,3,height_ratios=[1,1.05],hspace=.3,wspace=.2)
for i,(im,t,v) in enumerate(((roman('2026-11-12'),'Roman F062, 2026-11-12 (before)',25),(roman('2026-12-08'),'Roman F062, 2026-12-08',60),(hst,'HST F606W, 2026-12-23',60))):
    a=fig.add_subplot(G[0,i]);a.imshow(im,origin='lower',extent=[F/2,-F/2,-F/2,F/2],cmap='gray_r',vmin=-4,vmax=v);a.set_title(t,fontsize=11)
    for k,c in(('A',CA),('B',CB)):
        x,y=(P[k][0]-R0)*3600*cd,(P[k][1]-D0)*3600;a.add_patch(plt.Circle((x,y),.17,fill=False,ec=c,lw=1.6));a.text(x-.24,y,k,color=c,fontsize=13,weight='bold',va='center')
    a.set_xticks([]);a.set_yticks([]);a.plot([1.05,.55],[-1.05,-1.05],'k',lw=2);a.text(.8,-1.0,'0.5"',ha='center',fontsize=9)
from snfit import *
T=pd.read_csv('rubin_AB.csv');M=mk('salt3');tt=np.linspace(61362,61412,120)
fitp={'A':np.array([float(v) for v in open('fit_A.txt').read().split()]),'B':np.array([float(v) for v in open('fit_B.txt').read().split()])}
for j,(b,lab) in enumerate((('lsstr','r band (open: Roman F062, HST F606W)'),('lssti','i band (Rubin i)'))):
    a=fig.add_subplot(G[1,j] if j else G[1,0])
    for k,c in(('A',CA),('B',CB)):
        t=T[(T.comp==k)&(T.band==b)&(T.err<250)];a.errorbar(t.mjd-61380,t.flux,t.err_adopted,fmt='o',color=c,ms=6,label=f'{k} ({"north" if k=="A" else "south"})')
        M.set(z=.771,t0=fitp[k][0],x0=fitp[k][1],x1=fitp[k][2],c=fitp[k][3],mwebv=EBV);a.plot(tt-61380,M.bandflux(b,tt,zp=31.4,zpsys='ab'),color=c,lw=1.4,alpha=.75)
        if b=='lsstr':
            for m,f,e,mk_ in((61382.12,{'A':721,'B':611}[k],45,'s'),(61397.46,{'A':176,'B':800}[k],35,'D')): a.errorbar(m-61380,f,e,fmt=mk_,mfc='w',mec=c,color=c,ms=7)
    a.set_title(lab,fontsize=10.5);a.set_xlim(-14,30);a.set_ylim(-150,2900 if j else 1600);a.set_xlabel('days after 2026-12-06.0 UTC');a.axhline(0,color='.7',lw=.7);a.grid(alpha=.2)
    if j==0:a.set_ylabel('flux (nJy)');
    a.legend(fontsize=9,loc='upper left')
a=fig.add_subplot(G[1,2]);L=[]
r=T[T.err<170];
for b,mkk in(('lsstr','o'),('lssti','^')):
    p=r[r.band==b].pivot(index='mjd',columns='comp',values=['flux','err_adopted']).dropna();q=p['flux']['B']/p['flux']['A'];e=q*np.hypot(p['err_adopted']['A']/p['flux']['A'],p['err_adopted']['B']/p['flux']['B']);a.errorbar(q.index-61380,q,e,fmt=mkk,color='.25',ms=6,label=f'Rubin {b[-1]}')
a.errorbar([2.12],[.847],[.067],fmt='s',mfc='w',color='.25',ms=7,label='Roman F062');a.errorbar([17.46],[800/176],[800/176*35/176],fmt='D',mfc='w',color='.25',ms=7,label='HST F606W')
a.axhline(1,color='.6',ls='--',lw=1);a.set_yscale('log');a.set_yticks([.5,1,2,4]);a.set_yticklabels(['0.5','1','2','4']);a.minorticks_off();a.set_title('Flux ratio B / A',fontsize=10.5);a.set_xlabel('days after 2026-12-06.0 UTC');a.legend(fontsize=9,loc='upper left');a.grid(alpha=.2)
fig.savefig('fig_two_supernovae.png',dpi=105,bbox_inches='tight')
