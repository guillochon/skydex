"""Digitized Sky Survey plates: aperture photometry at proper-motion-corrected Gaia positions, calibrated on field stars as a smooth function of G and BP-RP; the star's residual is compared with red stars of similar brightness."""
import numpy as np,pandas as pd,json,warnings;warnings.simplefilter("ignore")
from astropy.io import fits;from astropy.wcs import WCS;from astropy.time import Time
from photutils.aperture import CircularAperture,CircularAnnulus,aperture_photometry,ApertureStats
from scipy.ndimage import median_filter
G=pd.read_csv("gaia_pm.csv").fillna(dict(pmra=0,pmdec=0));SID=490716751059021056
G=G[(G.ra-61.534262).abs()*np.cos(np.radians(67.98))<7/60];G=G[(G.dec-67.98155).abs()<7/60].reset_index(drop=True)
YR=dict(poss1_red=1954.08,poss1_blue=1954.08,quickv=1983.84,poss2ukstu_red=1993.72,poss2ukstu_blue=1994.02,poss2ukstu_ir=1997.85)
R={}
for v,yr in YR.items():
    H=fits.open(f"dss/{v}.fits")[0];d=H.data.astype(float);h=H.header;w=WCS(h);dt=yr-2016;pix=h["PLTSCALE"]*h["XPIXELSZ"]/1000
    ra=G.ra+G.pmra*dt/3.6e6/np.cos(np.radians(G.dec));de=G.dec+G.pmdec*dt/3.6e6;x,y=w.all_world2pix(ra,de,0);x=np.array(x);y=np.array(y)
    X=(x[:,None]-x);Y=(y[:,None]-y);s=np.hypot(X,Y)*pix;np.fill_diagonal(s,99);g=G.g.values if "g" in G else G.gmag.values
    iso=np.array([not((s[i]<9)&(g<g[i]+2)).any() for i in range(len(g))])
    def cen(i,b=4.):
        r=int(np.ceil(b/pix));a,c=int(round(y[i])),int(round(x[i]));
        if a-r<0 or c-r<0 or a+r+1>d.shape[0] or c+r+1>d.shape[1]:return np.nan,np.nan
        q=d[a-r:a+r+1,c-r:c+r+1];q=np.clip(q-np.percentile(q,40),0,None);yy,xx=np.mgrid[-r:r+1,-r:r+1];return (q*xx).sum()/q.sum()+c-x[i],(q*yy).sum()/q.sum()+a-y[i]
    br=np.where(iso&(g<17)&(g>13.5))[0];o=np.array([cen(i) for i in br]);
    # local astrometric offset: smooth plane
    k=np.isfinite(o[:,0]);A=np.c_[np.ones(k.sum()),x[br][k],y[br][k]]
    for j in(0,1):
        t=o[k,j];m=np.ones(len(t),bool)
        for _ in range(5):c=np.linalg.lstsq(A[m],t[m],rcond=None)[0];rr=t-A@c;m=abs(rr)<3*1.4826*np.median(abs(rr[m]))
        if j==0:x2=x+c[0]+c[1]*x+c[2]*y;sx=1.4826*np.median(abs(rr))*pix
        else:y2=y+c[0]+c[1]*x+c[2]*y;sy=1.4826*np.median(abs(rr))*pix
    P=np.c_[x2,y2];ok=(P>20/pix).all(1)&(P<d.shape[0]-20/pix).all(1);idx=np.where(ok)[0]
    f=aperture_photometry(d,CircularAperture(P[idx],2.7/pix))["aperture_sum"].value if False else np.array(aperture_photometry(d,CircularAperture(P[idx],2.7/pix))["aperture_sum"])
    st=ApertureStats(d,CircularAnnulus(P[idx],7/pix,12/pix));n=np.pi*(2.7/pix)**2;net=f-st.median*n;sd=st.mad_std*np.sqrt(n)
    T=pd.DataFrame(dict(i=idx,net=net,sn=net/sd,g=g[idx],c=G.bp_rp.values[idx],iso=iso[idx],sid=G.source_id.values[idx]))
    T["m"]=-2.5*np.log10(T.net.where(T.net>0));q=T.iso&T.m.notna()&T.c.notna()&T.g.between(14.5,19.3)&(T.sn>3)&(T.sid!=SID)
    F=lambda T:np.c_[np.ones(len(T)),T.g-17.4,(T.g-17.4)**2,(T.g-17.4)**3,T.c-2,(T.c-2)**2,(T.c-2)*(T.g-17.4)]
    # fit G as function would invert; here fit instrumental mag and convert with local slope
    Q=T[q];m=np.ones(len(Q),bool)
    for _ in range(8):c=np.linalg.lstsq(F(Q)[m],Q.m.values[m],rcond=None)[0];rr=Q.m.values-F(Q)@c;s0=1.4826*np.median(abs(rr[m]));m=abs(rr)<3*s0
    t=T[T.sid==SID].iloc[[0]];slope=c[1]+c[6]*(2.8-2);res=(t.m.values[0]-(F(t)@c)[0])/slope
    near=Q[(Q.g.between(16.6,18.2))&(Q.c>1.9)];rn=(near.m.values-F(near)@c)/(c[1]+c[6]*(near.c.values-2))
    R[v]=dict(year=yr,sn=float(t.sn.values[0]),residual_mag=float(res),slope=float(slope),field_red_n=len(near),field_red_median=float(np.median(rn)),field_red_scatter=float(1.4826*np.median(abs(rn-np.median(rn)))),field_red_max=float(rn.max()),field_red_fainter_03=int((rn>.3).sum()),reddest=float(near.c.max()),astrom_scatter=[float(sx),float(sy)])
    print(v,{k:(np.round(z,2) if not isinstance(z,int) else z) for k,z in R[v].items()})
json.dump(R,open("plates.json","w"),indent=1)
