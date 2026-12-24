"""DECam: aperture photometry (r=5 px=1.3") of the target and field stars of the same colour on the same CCD; result = magnitudes below the Gaia 2019 level (G=15.18)"""
import glob,warnings;warnings.simplefilter("ignore")
import numpy as np,pandas as pd
from astropy.io import fits;from astropy.wcs import WCS
G=pd.read_csv("gaia_cone.csv");RA,DE=241.0878829,-59.3232779;cd=np.cos(np.radians(DE));G["c"]=G.bp-G.rp;tg=int(np.argmin(G.sep));X=(G.ra.values-RA)*cd*3600;Y=(G.dec.values-DE)*3600
nb=int(np.argmin(abs(G.g-15.8553)+10*(G.sep>9)));f4=int(np.argmin(abs(G.sep-5.45)));rows=[]
def ap(im,x,y,sat,r=5.):
    a,c=x,y;ny,nx=im.shape
    for it in range(4):
        i0,j0=int(round(a)),int(round(c))
        if i0<6 or j0<6 or i0>nx-7 or j0>ny-7: return (np.nan,)*5
        z=im[j0-5:j0+6,i0-5:i0+6];v=np.mgrid[-5:6,-5:6];W=np.clip(z-np.percentile(z,20),0,None)*np.exp(-((v[0]+j0-c)**2+(v[1]+i0-a)**2)/12);t=W.sum()+1e-9;a,c=i0+(W*v[1]).sum()/t,j0+(W*v[0]).sum()/t
    if np.hypot(a-x,c-y)>4: return (np.nan,)*5
    n=26;ja,ia=max(0,j0-n),max(3,i0-n);s=im[ja:j0+n+1,ia:i0+n+1];yy,xx=np.mgrid[ja:ja+s.shape[0],ia:ia+s.shape[1]];d=np.hypot(xx-a,yy-c);an=s[(d>14)&(d<25)];b=np.median(an);b=np.median(an[an<b+2*1.48*np.median(abs(an-b))]);w=np.clip(r+.5-d,0,1);return ((s-b)*w).sum(),s[d<4].max(),a,c,1.48*np.median(abs(an-b))
for f in sorted(glob.glob("dc/*.fz")):
    H=fits.open(f);h=[h for h in H if h.data is not None][0];im=h.data.astype(float);w=WCS(h.header);yr=2000+(H[0].header["MJD-OBS"]-51544.5)/365.25;dt=(yr-2016)/3.6e6;sat=h.header.get("SATURATE",40000)
    x,y=w.all_world2pix(G.ra+G.pmra.fillna(0)*dt/cd,G.dec+G.pmdec.fillna(0)*dt,0);ny,nx=im.shape;t=ap(im,x[tg],y[tg],sat)
    if not np.isfinite(t[0]): print(f,"target off chip",x[tg]);continue
    I=[i for i in np.where((x>25)&(x<nx-25)&(y>25)&(y<ny-25)&G.g.between(14.5,18.6)&(G.c.sub(1.63).abs()<.35))[0] if ((np.hypot(X-X[i],Y-Y[i])<3.6)&(G.g<G.g[i]+4)).sum()==1]
    F=np.array([ap(im,x[i],y[i],sat)[:2] for i in I]);o=np.isfinite(F[:,0])&(F[:,0]>0)&(F[:,1]<sat*.75);I=np.array(I)[o];F=F[o];z=G.g.values[I]+2.5*np.log10(F[:,0]);cc=G.c.values[I]-1.63;g=np.ones(len(z),bool)
    for _ in range(8): p=np.polyfit(cc[g],z[g],1);r=z-np.polyval(p,cc);s=1.4826*np.median(abs(r[g]));g=abs(r)<3*s
    m=p[1]-2.5*np.log10(t[0]);er=np.hypot(s,1.0857*t[4]*9/t[0]);n=ap(im,x[nb],y[nb],sat);mn=np.polyval(p,G.c[nb]-1.63)-2.5*np.log10(n[0])-G.g[nb] if np.isfinite(n[0]) and n[1]<sat*.75 else np.nan
    v=ap(im,x[f4],y[f4],sat);mv=np.polyval(p,G.c[f4]-1.63)-2.5*np.log10(v[0])-G.g[f4] if np.isfinite(v[0]) and v[0]>0 else np.nan
    q=dict(file=f[3:-8],yr=round(yr,3),band=H[0].header["FILTER"][0],fainter=round(m-15.18,3),err=round(er,3),ncal=int(g.sum()),scatter=round(s,3),peak=round(t[1]),sat=sat,ctl_bright=round(float(mn),3),ctl_faint=round(float(mv),3),xpix=round(t[2]));rows.append(q);print(q,flush=True)
pd.DataFrame(rows).to_csv("decam.csv",index=False)
