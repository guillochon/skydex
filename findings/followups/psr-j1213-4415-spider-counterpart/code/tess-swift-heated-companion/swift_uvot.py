"""Swift UVOT forced aperture photometry per exposure at orbital phase, XRT counts, blank-aperture controls"""
import numpy as np,glob,warnings,json;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS;from astropy.time import Time;from astropy.coordinates import SkyCoord,EarthLocation;import astropy.units as u
ra,de=183.49266,-44.25691;P,T0=0.242309521,60000.09856;c=SkyCoord(ra*u.deg,de*u.deg);loc=EarthLocation.of_site if 0 else EarthLocation.from_geocentric(0,0,0,unit='m')
ZP=dict(uuu=18.34,uw1=17.44,um2=16.85,uw2=17.38);AB=dict(uuu=1.02,uw1=1.51,um2=1.69,uw2=1.73);rng=np.random.default_rng(0);rows=[]
def ap(d,x,y,r,s):
    yy,xx=np.ogrid[:d.shape[0],:d.shape[1]];return np.hypot(xx-x,yy-y)<r/s
for f in sorted(glob.glob('swift/*_sk.img.gz')):
    b=f[-13:-10];e=fits.open(f.replace('_sk','_ex'));tot=[0,0,0];ctl=0
    for h in fits.open(f)[1:]:
        ex=e[h.header['EXTNAME'].replace('I','E') if 0 else h.header['EXTNAME']] if h.header['EXTNAME'] in e else e[1];w=WCS(h.header);s=abs(h.header['CDELT1'])*3600;x,y=w.all_world2pix([[ra,de]],0)[0]
        k=int(60/s);X,Y=int(round(x)),int(round(y));cut=h.data[Y-k:Y+k+1,X-k:X+k+1].astype(float);t=h.header['EXPOSURE'];wx=WCS(ex.header).all_world2pix([[ra,de]],0)[0];te=float(ex.data[int(round(wx[1])),int(round(wx[0]))])
        if Y-k<0 or X-k<0 or Y+k+1>h.data.shape[0] or X+k+1>h.data.shape[1]:print(b,'target near or off the edge',X,Y,h.data.shape);continue
        gx,gy=x-X+k,y-Y+k;yy,xx=np.mgrid[:2*k+1,:2*k+1];r=np.hypot(xx-gx,yy-gy)*s;src=r<5;n=cut[src].sum();bk=(r>27.5)&(r<50);B=np.median([cut[(np.hypot(xx-(gx+38/s*np.cos(q)),yy-(gy+38/s*np.sin(q)))*s<5)].sum() for q in np.arange(0,2*np.pi,.3)])
        mid=(h.header['TSTART']+h.header['TSTOP'])/2;mj=Time(h.header['MJDREFI']+h.header['MJDREFF']+mid/86400,format='mjd',scale='tt',location=loc);tb=mj.tdb.mjd+mj.light_travel_time(c).to_value('day');ph=(tb-T0)/P%1;sig=np.sqrt(max(n,1)+B*.1)
        tot[0]+=n;tot[1]+=B;tot[2]+=te;rate=(n-B)/te if te else 0;er=sig/te if te else 0
        print(b,'exp %.0f'%te,'MJD %.4f phase %.3f'%(tb,ph),'N %.0f B %.1f rate %.4f+-%.4f'%(n,B,rate,er),'mag(Vega) %.2f+-%.2f AB %.2f'%(ZP[b]-2.5*np.log10(rate),1.086*er/rate,ZP[b]+AB[b]-2.5*np.log10(rate)) if rate>2*er else '3sig limit AB > %.2f'%(ZP[b]+AB[b]-2.5*np.log10(max(rate,0)+3*er)));rows.append([b,tb,ph,te,rate,er])
    n,B,T=tot
    if T==0:continue
    r=(n-B)/T;er=np.sqrt(n+.1*B)/T;print('  TOTAL',b,'%.0f s rate %.4f+-%.4f AB %.2f'%(T,r,er,ZP[b]+AB[b]-2.5*np.log10(max(r,1e-9))))
json.dump([[x if isinstance(x,str) else float(x) for x in r] for r in rows],open('out/uvot.json','w'))
N=B=0;X=0
for f in sorted(glob.glob('swift/*po_cl.evt.gz')):
    d=fits.open(f)[1].data;hd=fits.open(f)[1].header;PI=d['PI'];m=(PI>=30)&(PI<=1000)
    tl=[k for k in hd if k.startswith('TTYPE') and hd[k]=='X'][0][5:];x0,y0=hd['TCRPX'+tl],hd['TCRPX%d'%(int(tl)+1)];xt=x0+(ra-hd['TCRVL'+tl])*np.cos(np.radians(hd['TCRVL%d'%(int(tl)+1)]))/hd['TCDLT'+tl];yt=y0+(de-hd['TCRVL%d'%(int(tl)+1)])/hd['TCDLT%d'%(int(tl)+1)]
    r=np.hypot(d['X']-xt,d['Y']-yt)*2.357;n=(m&(r<23.6)).sum();b=(m&(r>70)&(r<200)).sum()*23.6**2/(200**2-70**2);h=fits.open(f.replace('/event','')[:-18] if 0 else glob.glob('swift/'+f.replace('\\','/').split('/')[1][:13]+'xpc_ex.img.gz')[0])[0];w=WCS(h.header);q=w.all_world2pix([[ra,de]],0)[0];te=float(h.data[int(round(q[1])),int(round(q[0]))]);print('XRT',f[-27:-18],'n',n,'bkg %.2f'%b,'eff exp %.0f'%te);N+=n;B+=b;X+=te
from scipy.optimize import brentq;from scipy.stats import poisson
S=brentq(lambda s:poisson.cdf(N,s+B)-.05,0,40);print('XRT total N',N,'B',B,'exp',X,'95%% UL counts %.1f -> %.2e ct/s (÷0.8 PSF %.2e) -> FX(0.3-10) ~ %.1e cgs'%(S,S/X,S/X/.8,S/X/.8*4.0e-11))
