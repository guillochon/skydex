import numpy as np,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.ndimage import maximum_filter
H=fits.open('cut_jfq8on010_drc.fits');im=H[0].data.astype(float);w=WCS(H[0].header);h=H[0].header
zp=-2.5*np.log10(h['PHOTFLAM'])-5*np.log10(h['PHOTPLAM'])-2.408;im=im*10**(-.4*(zp-31.4));wht=H['WHT'].data
print('ZP',round(zp,3));yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]
def ap(x,y,r,s=5):
    x0,y0=int(x)-14,int(y)-14;sub=im[y0:y0+29,x0:x0+29];o=(np.arange(s)+.5)/s-.5
    Y,X=np.mgrid[y0:y0+29,x0:x0+29];m=sum((np.hypot(X+a-x,Y+b-y)<r) for a in o for b in o)/s**2
    return (sub*m).sum(),m.sum()
def cen(x,y,b=2):
    for _ in range(8):
        X0,Y0=int(round(x)),int(round(y));s=slice(Y0-b,Y0+b+1),slice(X0-b,X0+b+1);d=np.clip(im[s],0,None);x,y=(d*xx[s]).sum()/d.sum(),(d*yy[s]).sum()/d.sum()
    return x,y
def sky(x,y,a=12,b=30):
    r=np.hypot(xx-x,yy-y);v=im[(r>a)&(r<b)];m=np.median(v);s=1.4826*np.median(abs(v-m));v=v[abs(v-m)<3*s];return v.mean(),v.std()
pk=(im==maximum_filter(im,21))&(im>60);st=[]
for y,x in zip(*np.where(pk)):
    if 40<x<im.shape[1]-40 and 40<y<im.shape[0]-40:
        try: cx,cy=cen(x,y);b,_=sky(cx,cy)
        except ValueError: continue
        f=[ap(cx,cy,r)[0]-b*ap(cx,cy,r)[1] for r in(1.5,3,4,6,10)]
        if .2<f[0]/f[4]<.95 and .6<f[1]/f[4]<1 : st.append((x,y,f[4],f[0]/f[4],f[1]/f[4],f[2]/f[4],f[3]/f[4]))
st=np.array(st);C=np.median(st[:,4]);print('ee3/ee10',C,len(st))
EE10=0.914 # ACS F606W encircled energy in 0.5" (Bohlin 2016)
P={'A':(150.323067,2.449178),'B':(150.323035,2.448953),'G':(150.323206,2.449253)}
q={}
for k in P:
    x,y=cen(*[float(v) for v in w.wcs_world2pix(*P[k],0)]);q[k]=(x,y);s=w.wcs_pix2world(x,y,0);b,sd=sky(1643-943,700.,20,45) if 0 else sky(*[float(v) for v in w.wcs_world2pix(*P['B'],0)],20,45)
    f=[(ap(x,y,r)[0]-b*ap(x,y,r)[1]) for r in(1.5,3,4)];print(k,'dE,dN vs Roman',round((s[0]-P[k][0])*3600,3),round((s[1]-P[k][1])*3600,3),'ap1.5,3,4',np.round(f,1),'tot',round(f[1]/C/EE10),'+-',round(sd*np.sqrt(np.pi*9)*1.3/C/EE10))
a,b=q['A'],q['B'];print('A-B sep',np.hypot(a[0]-b[0],a[1]-b[1])*.05)
# blank-sky scatter for the r=3 px aperture near the pair
rng=np.random.default_rng(0);v=[]
for _ in range(600):
    x,y=q['B'][0]+rng.uniform(-90,90),q['B'][1]+rng.uniform(-90,90);b,_s=sky(x,y);v.append(ap(x,y,3)[0]-b*ap(x,y,3)[1])
v=np.array(v);s=1.4826*np.median(abs(v-np.median(v)));print('blank ap sd',s,'total-flux sd',s/C/EE10,'med',np.median(v))
