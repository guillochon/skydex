import glob,numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS;from astropy.time import Time;from scipy.stats import poisson;from scipy.optimize import brentq
from targets import T
for n in('J0738','J0006','J0847'):
    ev=glob.glob(f'xray/{n}_*EventList*')
    if not ev:print(n,'no ev');continue
    h=fits.open(ev[0]);d=h[1].data;ra,de=T[n];c=np.cos(np.radians(de));r=np.hypot((d['RA']-ra)*c,d['DEC']-de)*3600;E=d['PI'];hd=h[1].header;ref=hd.get('MJDREF',51543.875)
    ex=[f for f in glob.glob(f'xray/{n}_*_024_Expo*')];xp=np.nan
    if ex:
        q=fits.open(ex[0]);w=WCS(q[0].header).celestial;x,y=w.all_world2pix(ra,de,0);xp=float(q[0].data[int(round(float(y))),int(round(float(x)))])
    for lo,hi in((200,2300),(200,600),(600,2300),(2300,5000)):
        m=(E>=lo)&(E<hi);N=((r<30)&m).sum();b=((r>90)&(r<300)&m).sum()*30**2/(300**2-90**2)
        up=brentq(lambda s:poisson.cdf(N,s+b)-.0027,.01,60);print(n,lo,hi,'N',N,'bkg %.2f'%b,'exp %.0f s'%xp,'3sig upper cts %.1f'%up,'F<%.1e (EEF .75, ecf 1.07e12)'%(up/.75/xp/1.074e12))
    t=d['TIME'][r<300];print('   dates',Time(ref+np.percentile(t,[0,50,100])/86400,format='mjd').iso)
