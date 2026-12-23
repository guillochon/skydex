"""DSS plates: aperture density at the Gaia position moved to the plate epoch, calibrated by a local quadratic of G and colour on field stars; star vs its expected value from DECam/Gaia. Controls: stars within 0.5 mag."""
import glob,numpy as np,pandas as pd,warnings,json
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
warnings.simplefilter("ignore");out=[]
for f in sorted(glob.glob("dss/*.fits")):
    H=fits.open(f);h=H[0].header;im=H[0].data.astype(float);w=WCS(h);k=f[4];do=h["DATE-OBS"][:10];mj=Time(do).mjd;G=pd.read_csv(f"gaia_{k}.csv");dt=(mj-57388.5)/365.25
    G["r0"]=G.ra+G.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(G.dec));G["d0"]=G.dec+G.pmdec.fillna(0)*dt/3.6e6;x,y=w.all_world2pix(G.r0,G.d0,0);pix=h.get("PLTSCALE",67.2)*h.get("XPIXELSZ",15)/1000
    yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]
    def ap(a,b,r=3.0):
        i,j=int(round(a)),int(round(b));n=int(14/pix)
        if i<n or j<n or i>=im.shape[1]-n or j>=im.shape[0]-n: return np.nan,np.nan
        s=im[j-n:j+n+1,i-n:i+n+1];d=np.hypot(xx[j-n:j+n+1,i-n:i+n+1]-a,yy[j-n:j+n+1,i-n:i+n+1]-b)*pix;q=s[(d>8)&(d<13)];m=np.median(q);sg=1.4826*np.median(abs(q-m));return (s[d<r]-m).sum(),sg*np.sqrt((d<r).sum())*1.5
    # frame offset from bright stars
    v=(G.g>14.5)&(G.g<17.5);dx,dy=[],[]
    for a,b in zip(x[v],y[v]):
        i,j=int(round(a)),int(round(b))
        if 8<i<im.shape[1]-9 and 8<j<im.shape[0]-9:
            s=im[j-5:j+6,i-5:i+6];s=np.clip(s-np.percentile(s,30),0,None);dx.append((s*xx[j-5:j+6,i-5:i+6]).sum()/s.sum()-a);dy.append((s*yy[j-5:j+6,i-5:i+6]).sum()/s.sum()-b)
    ox,oy=np.median(dx),np.median(dy)
    A=np.array([ap(a+ox,b+oy) for a,b in zip(x,y)]);G["f"],G["fe"]=A.T;G["col"]=G.bp-G.rp
    nn=np.array([np.sort(np.hypot((G.ra-r)*np.cos(np.radians(d)),G.dec-d)*3600)[1] for r,d in zip(G.ra,G.dec)])
    c=(nn>9)&(G.g>16.2)&(G.g<20)&G.f.gt(0)&(G.f/G.fe>3)&G.col.between(-.3,2)&(G.sep>1)&(G.vf!="VARIABLE");q=G[c]
    X=lambda d:np.c_[np.ones(len(d)),np.log10(d.f),np.log10(d.f)**2,d.col,d.col**2];g=np.ones(len(q),bool)
    for _ in range(6): p=np.linalg.lstsq(X(q)[g],q.g[g],rcond=None)[0];r=q.g-X(q)@p;s=1.4826*np.median(abs(r[g]-np.median(r[g])));g=(abs(r)<3.5*s).values
    st=G.iloc[[0]];sm=q[abs(q.g-st.g.values[0])<.6];rs=sm.g-X(sm)@p;dm=float((X(st)@p)[0]-st.g.values[0]) if st.f.values[0]>0 else np.nan
    o=dict(star=k,survey=h.get("SURVEY"),date=do,offset=[round(ox*pix,2),round(oy*pix,2)],n_cal=int(g.sum()),snr=round(float(st.f.values[0]/st.fe.values[0]),1),fainter_by=round(dm,2),scatter_similar=round(float(1.4826*np.median(abs(rs-rs.median()))),2),n_similar=len(sm),blue_n=int((q.col<.5).sum()));out.append(o);print(o)
json.dump(out,open("plates.json","w"),indent=1)
