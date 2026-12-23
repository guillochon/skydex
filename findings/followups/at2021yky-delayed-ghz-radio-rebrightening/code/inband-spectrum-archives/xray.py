import glob,numpy as np;from astropy.io import fits
from scipy.stats import gamma
RA,D=16.959277,27.314787
R=dict(e=[0,0,0,0],l=[0,0,0,0])
for f in sorted(glob.glob('xrt/*evt.gz')):
    h=fits.open(f);e=h[1].data;hd=h[1].header
    # sky pixel wcs
    c={hd[k]:k[5:] for k in hd if k.startswith('TTYPE')};i,j=c['X'],c['Y']
    x0=hd['TCRPX'+i]+(RA-hd['TCRVL'+i])*np.cos(np.radians(hd['TCRVL'+j]))/hd['TCDLT'+i];y0=hd['TCRPX'+j]+(D-hd['TCRVL'+j])/hd['TCDLT'+j]
    px=abs(hd['TCDLT'+j])*3600;m=(e['PI']>=30)&(e['PI']<=1000)&(e['GRADE']<=12);r=np.hypot(e['X']-x0,e['Y']-y0)*px
    s=(m&(r<30)).sum();b=(m&(r>70)&(r<200)).sum();T=hd['EXPOSURE'];off=np.hypot((RA-hd['RA_PNT'])*np.cos(np.radians(D)),D-hd['DEC_PNT'])*60
    k='l' if '/sw0009' in f.replace('\\','/') else 'e'
    for q,v in enumerate((T,s,b,1)):R[k][q]+=v
    print(f[-26:-15],hd['DATE-OBS'][:10],round(T),'src',s,'bkg-scaled %.2f'%(b*900/(200**2-70**2)),'off %.1f'%off)
R['all']=[a+b for a,b in zip(R['e'],R['l'])]
dl=1.069e27
for k,(T,s,b,n) in R.items():
    B=b*900/(200**2-70**2)
    # Bayesian 3 sigma upper limit, flat prior s>=0
    g=np.linspace(0,60,60001);p=g*0+np.exp(-(g+B))*(g+B)**s;c=np.cumsum(p)/p.sum();u=g[np.searchsorted(c,.9973)]
    # EEF 30" ~0.85; ECF 0.3-10 keV cps->unabs flux ~ 4.0e-11 for Gamma=1.8,NH 6e20
    F=u/T/0.85*4.0e-11;print(k,'T %.0f src %d bkg %.2f UL counts %.1f rate %.2e F %.2e L %.2e'%(T,s,B,u,u/T/.85,F,F*4*np.pi*dl**2))
