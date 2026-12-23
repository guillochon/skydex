"""Aperture photometry (radius 3 px = 3 arcsec, sky annulus 7-12 px) at Gaia DR3 positions moved to the epoch, on PTF or ZTF cutouts. usage: ap_phot.py ptf|ztf -> <survey>_raw.csv for im_cal.py
A star counts as isolated if no Gaia source within 8 arcsec is brighter than 2.5 mag below it."""
import glob,os,sys,warnings,numpy as np,pandas as pd;warnings.simplefilter("ignore")
from multiprocessing import Pool
from astropy.io import fits;from astropy.wcs import WCS
from photutils.aperture import CircularAperture,CircularAnnulus,aperture_photometry,ApertureStats
G=pd.read_csv("gaia_pm.csv").fillna(dict(pmra=0,pmdec=0));SID=490716751059021056
G=G[(abs(G.ra-61.534262)*np.cos(np.radians(67.98))<.075)&(abs(G.dec-67.98155)<.075)].reset_index(drop=True);g=G.gmag.values
X=(G.ra-61.53).values*np.cos(np.radians(67.98))*3600;Y=(G.dec-67.98).values*3600;ISO=np.array([((np.hypot(X-X[i],Y-Y[i])<8)&(g<g[i]+2.5)).sum()==1 for i in range(len(g))])
KEEP=(ISO&(g>13.8)&(g<18.6))|(G.source_id.values==SID)
R=3.
def one(f):
    try:H=fits.getheader(f);d=fits.getdata(f).astype(float)
    except Exception:return f,"unreadable"
    p=os.path.basename(f)[:-5].split("_");mj=float(p[0]);dt=(mj-57388.5)/365.25;s=G[KEEP]
    x,y=WCS(H).all_world2pix(s.ra+s.pmra*dt/3.6e6/np.cos(np.radians(s.dec)),s.dec+s.pmdec*dt/3.6e6,0);x=np.array(x);y=np.array(y);gg=s.gmag.values
    inside=lambda m:(x>m)&(y>m)&(x<d.shape[1]-1-m)&(y<d.shape[0]-1-m)
    o=[];fw=[]
    for i in np.where(inside(8)&(gg<16.8))[0]:
        a,b=int(round(y[i])),int(round(x[i]));q=d[a-4:a+5,b-4:b+5];q=q-np.median(d[a-7:a+8,b-7:b+8]);q=np.where(q>.03*q.max(),q,0);yy,xx=np.mgrid[-4:5,-4:5];t=q.sum();cx,cy=(q*xx).sum()/t,(q*yy).sum()/t
        o.append((cx+b-x[i],cy+a-y[i]));fw.append(2.355*np.sqrt(((q*((xx-cx)**2+(yy-cy)**2)).sum()/t)/2))
    if len(o)<5:return f,"few stars"
    off=np.median(o,0);x+=off[0];y+=off[1];ok=inside(5)&np.isfinite(x);P=np.c_[x[ok],y[ok]]
    a=np.array(aperture_photometry(d,CircularAperture(P,R))["aperture_sum"]);st=ApertureStats(d,CircularAnnulus(P,7,12));n=np.pi*R*R;gain=H.get("GAIN",H.get("GAIN_E",6.)) or 6.;f0=a-st.median*n
    T=pd.DataFrame(dict(sid=s.source_id.values[ok],flux=f0,err=np.sqrt(n*st.mad_std**2*(1+n/300)+np.clip(f0,0,None)/gain),g=gg[ok],bp_rp=s.bp_rp.values[ok],vf=s.vf.values[ok],iso=True));T["cov"]=np.where((P.min(1)>12)&(d.shape[1]-1-P[:,0]>12)&(d.shape[0]-1-P[:,1]>12),1.,.93)
    T["mjd"]=mj;T["band"]=p[1];T["fwhm"]=np.median(fw);T["npsf"]=len(o);T["off"]=np.hypot(*off);i=np.where(s.source_id.values==SID)[0][0];T["edge"]=min(x[i],y[i],d.shape[1]-1-x[i],d.shape[0]-1-y[i]);T["moon"]=0.
    T["field"]=int(p[2]) if len(p)>2 else int(H["PTFFIELD"]);T["ccd"]=int(p[3])*10+int(p[4]) if len(p)>2 else int(H["CCDID"]);return f,T
if __name__=="__main__":
    S=sys.argv[1];F=sorted(glob.glob(S+"im/*.fits"))
    with Pool(2) as p:Q=p.map(one,F,chunksize=16)
    bad=[(os.path.basename(f),t) for f,t in Q if isinstance(t,str)];print(len(F),"failed",len(bad),bad[:5]);pd.concat([t for _,t in Q if not isinstance(t,str)]).to_csv(S+"_raw.csv",index=False)
