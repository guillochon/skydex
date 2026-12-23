# what a hidden singular isothermal lens between A and B would have to be
import numpy as np,astropy.units as u,astropy.constants as K
from astropy.cosmology import Planck18 as P
S=.818;asec=np.pi/180/3600
print('zs zl sigma[km/s] M_E[1e10 Msun] ratio(first/second) needed for 12,16,20 d delay, total magnification at 16 d')
for zs in(.85,1.0,1.15):
    for zl in(.1,.2,.3,.5,.7,.771):
        if zl>=zs-.02: continue
        Dl,Ds,Dls=P.angular_diameter_distance(zl),P.angular_diameter_distance(zs),P.angular_diameter_distance_z1z2(zl,zs)
        sig=np.sqrt(S/2*asec*(Ds/Dls).value/(4*np.pi))*K.c.to('km/s').value
        ME=((S/2*asec)**2*K.c**2/(4*K.G)*Dl*Ds/Dls).to('Msun').value/1e10
        pre=((1+zl)*Dl*Ds/Dls/K.c).to('day').value*.5*S*asec**2;o=[]
        for dt in(12,16,20):
            d=dt/pre;o.append(((S+d)/(S-d)) if d<S else np.nan)
        d=16/pre;b=d/2/(S/2) if d<S else np.nan
        print(zs,zl,round(sig),round(ME,2),np.round(o,2),'mu_tot',round(2/b,1) if b==b else None)
# the z=0.771 spiral as lens: sigma ~ 130 km/s
for zs in(.85,1.,1.15,1.5):
    D=P.angular_diameter_distance_z1z2(.771,zs)/P.angular_diameter_distance(zs);print('G thetaE',zs,round(float(4*np.pi*(130/299792.)**2*D/asec),3))
# chance of a second SN Ia: rate per 1e10 Msun per century range for star forming hosts
for r in(.1,.5): 
    R=r*2.0/100;print('rate/yr rest',R,'P(second within +-20 d observed)',R*40/365.25/1.771)
