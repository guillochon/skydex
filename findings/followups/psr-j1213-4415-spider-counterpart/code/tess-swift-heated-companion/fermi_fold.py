"""Fermi-LAT: weighted photon folding at the optical ephemeris, exposure taken from background photons in a surrounding ring."""
import numpy as np
from astropy.time import Time;from astropy.coordinates import SkyCoord,EarthLocation,get_body_barycentric
import astropy.units as u
rng=np.random.default_rng(1)
T,E,R,D,ty,Z=np.load('fermi/ev.npy').T;ra0,de0=183.49266,-44.25691
s=SkyCoord(ra0*u.deg,de0*u.deg);th=s.separation(SkyCoord(R*u.deg,D*u.deg)).deg
mjdtt=51910+7.428703703703703e-4+T/86400
# Earth-centre barycentre correction (spacecraft term < 25 ms); interpolated daily
g=np.arange(mjdtt.min()-1,mjdtt.max()+1,.5);p=get_body_barycentric('earth',Time(g,format='mjd',scale='tdb')).xyz.to_value(u.lightsecond);n=s.cartesian.xyz.value;t=mjdtt+np.interp(mjdtt,g,n@p)/86400
# PSF68 per type approx: sqrt((c0 (E/100)^-0.8)^2+c1^2); 68% radius deg
c0=np.array([9.4,6.1,4.2,2.6])[ty.astype(int)];c1=np.array([.35,.24,.17,.1])[ty.astype(int)];r68=np.hypot(c0*(E/100)**-.8,c1);sg=r68/2.2;ga=2.5
psf=(1-1/ga)/(2*np.pi*sg**2)*(1+(th/sg)**2/(2*ga))**-ga
ring=(th>2)&(th<4);A=np.pi*(16-4)
# background surface density per energy bin; source spectrum: PLEC-like counts, normalised by a fit per bin
eb=np.geomspace(200,3e5,19);k=np.digitize(E,eb)-1;w=np.zeros(len(E));ns=[]
for j in range(18):
    for q in range(4):
        m=(k==j)&(ty==q)
        if m.sum()<5:continue
        b=max((m&ring).sum(),1)/A;i=m&(th<2);x=psf[i]
        f=np.geomspace(1e-3,3e3,400);L=np.array([np.log(b+a*x).sum()-a for a in f]);a=f[L.argmax()] if L.max()>len(x)*np.log(b) else 0
        w[m]=a*psf[m]/(a*psf[m]+b);ns.append(a)
src=(th<2)&(w>.02);print('photons',len(E),'source-region w>0.02:',src.sum(),'sum w',w[src].sum(),'sum w^2',(w[src]**2).sum(),'fitted source counts',sum(ns))
P,T0=0.242309521,60000.09856
def H(per,use=src,m=2):
    ph=2*np.pi*((t-T0)/per);W=w[use];z=[]
    # exposure harmonics from ring photons (same field, same exposure), applied to the background+source alike
    o=[]
    for h in range(1,m+1):
        e=np.exp(1j*h*ph);x=(e[ring]).mean();o.append(((W*e[use]).sum()-W.sum()*x)/np.sqrt((W**2).sum()/2*(1+(W.sum()**2/(W**2).sum())/ring.sum())))
    return np.array(o)
a=H(P);print('Z1^2,Z2^2 at P:',abs(a[0])**2,(abs(a)**2).sum(),'phase of max h1',-0+np.angle(a[0])/2/np.pi)
span=t.max()-t.min();df=1/span
off=np.r_[-300:-2,3:301]*3.3;z=np.array([abs(H(1/(1/P+o*df)))**2 for o in off]);print('controls n',len(z),'mean Z1,h2',z.mean(0),' frac Z1>=obs',(z[:,0]>=abs(a[0])**2).mean(),'frac Z2>=obs',(z.sum(1)>=(abs(a)**2).sum()).mean(),'99% Z1',np.percentile(z[:,0],99))
z2=H(2*P);print('at 2P: ',abs(z2)**2)
W=w[src];N=2*(W.sum())  # fractional amplitude: 1+A cos => sum(w^2) A/2
S2=(W**2).sum();A1=lambda q:2*abs(q)*np.sqrt(S2/2)/S2;print('frac amplitude h1 of source flux %.3f; 1 sigma %.3f;'%(A1(a[0]),2*np.sqrt(S2/2)/S2),'95%% upper limit approx %.3f'%(A1(1)*np.sqrt(abs(a[0])**2+0)+1.645*A1(1)))
# injection: thin source photons
ok=[]
for A0 in (.1,.15,.2,.3):
    c=0
    for r in range(60):
        issrc=rng.random(len(t))<w;ph=2*np.pi*rng.random();keep=~issrc|(rng.random(len(t))<(1+A0*np.cos(2*np.pi*(t-T0)/P-ph))/(1+A0));c+=abs(H(P,src&keep,1)[0])**2>np.percentile(z[:,0],99)
    ok.append((A0,c/60))
print('injection recovery above 99% control',ok)
b=np.floor(((t-T0)/P%1)*10).astype(int);wb=np.bincount(b[src],w[src],10);eb_=np.bincount(b[ring],minlength=10)/ring.sum()*10;er=np.sqrt(np.bincount(b[src],w[src]**2,10));np.savetxt('out/lat_phase.csv',np.column_stack([np.arange(10)/10+.05,wb/eb_,er/eb_]),delimiter=',',header='phase,weighted,err');print(np.round(wb/eb_,1),np.round(er,1))
