"""Plate controls over 50' cutouts: signal-to-noise and calibrated magnitude of every isolated star of the target's magnitude, treated like the target."""
import numpy as np,pandas as pd,warnings,json;warnings.simplefilter("ignore")
from astropy.io import fits;from astropy.wcs import WCS;from astropy.coordinates import SkyCoord;import astropy.units as u
from photutils.aperture import CircularAperture,CircularAnnulus,aperture_photometry
SID=1540632634823343232;rng=np.random.default_rng(5)
G=pd.read_csv("gaia_wide.csv").fillna(dict(pmra=0,pmdec=0));P=pd.read_csv("ps1_wide.csv")
cg=SkyCoord(G.ra,G.dec,unit="deg");cp=SkyCoord(P.raMean,P.decMean,unit="deg");i,d,_=cg.match_to_catalog_sky(cp)
for b in "gri": G[b]=np.where((d.arcsec<1)&(P[b+"MeanPSFMag"].values[i]>0),P[b+"MeanPSFMag"].values[i],np.nan)
G["pt"]=(P.iMeanPSFMag.values[i]-P.iMeanKronMag.values[i])<.05
t=G.source_id==SID;it=int(np.where(t)[0][0]);print("target",G.loc[it,["g","r","i","gmag","bp_rp"]].round(3).to_dict(),"matched",G.g.notna().sum())
j1,j2,_,_=cg.search_around_sky(cg,10*u.arcsec);iso=np.ones(len(G),bool)
for a,b in zip(j1,j2):
    if a!=b and G.gmag[b]<G.gmag[a]+2.5: iso[a]=False
res={}
for s,y,b,lab in (("poss1_blue",1952.64,"g","POSS-I O"),("poss1_red",1952.64,"r","POSS-I E"),("quickv",1983.35,"g","Quick V"),("poss2ukstu_blue",1988.21,"g","POSS-II J"),("poss2ukstu_ir",1992.06,"i","POSS-II N"),("poss2ukstu_red",1992.09,"r","POSS-II F")):
    h=fits.open(f"dss50/{s}.fits")[0];img=h.data.astype(float);w=WCS(h.header);pix=w.proj_plane_pixel_scales()[0].value*3600;dt=y-2016
    ra=G.ra+G.pmra*dt/3.6e6/np.cos(np.radians(G.dec));de=G.dec+G.pmdec*dt/3.6e6;x,yy=w.world_to_pixel(SkyCoord(ra,de,unit="deg"));e=25/pix
    ok=(x>e)&(yy>e)&(x<img.shape[1]-e)&(yy<img.shape[0]-e)
    def ap(X,Y,r=3.):
        X,Y=np.atleast_1d(X),np.atleast_1d(Y);A=CircularAperture(np.c_[X,Y],r/pix);N=CircularAnnulus(np.c_[X,Y],10/pix,20/pix);bg=np.array([np.median(m.multiply(img)[m.data>0]) for m in N.to_mask()]);return aperture_photometry(img,A)["aperture_sum"].value-bg*A.area
    # local plate offsets: residual of bright-star centroids (plate solution is good to ~1")
    k=np.where(ok&iso&G.gmag.between(15,17.5)&(np.hypot(x-x[it],yy-yy[it])*pix<800))[0];off=[]
    for q in k:
        ix,iy=int(round(x[q])),int(round(yy[q]));n=int(4/pix)+1;c=img[iy-n:iy+n+1,ix-n:ix+n+1];c=np.clip(c-np.median(c)-.3*(c.max()-np.median(c)),0,None);Y,X=np.mgrid[-n:n+1,-n:n+1];off.append(((c*X).sum()/c.sum()+ix-x[q],(c*Y).sum()/c.sum()+iy-yy[q]))
    ox,oy=np.median(off,0);x=x+ox;yy=yy+oy
    F=np.full(len(G),np.nan);F[ok]=ap(x[ok],yy[ok])
    rx,ry=rng.uniform(e,img.shape[1]-e,4000),rng.uniform(e,img.shape[0]-e,4000);dm=np.array([np.min(np.hypot(x-a,yy-c)) for a,c in zip(rx,ry)])*pix;E=ap(rx[dm>12],ry[dm>12]);noise=1.4826*np.median(abs(E-np.median(E)));F-=np.median(E)
    sn=F/noise;m0=G.loc[it,b];col=(G.g-G.r) if b!="i" else (G.r-G.i)
    near=np.hypot(x-x[it],yy-yy[it])*pix<1500
    base=ok&iso&G.pt&(G.vf!="VARIABLE")&~t&G[b].notna()&near
    out=dict(plate=lab,offset_arcsec=[round(ox*pix,2),round(oy*pix,2)],target_sn=round(sn[it],1),noise=noise)
    for nm,cut in (("same mag +-0.15",base&(abs(G[b]-m0)<.15)),("0.5 fainter +-0.15",base&(abs(G[b]-m0-.5)<.15)),("same mag, blue",base&(abs(G[b]-m0)<.4)&(col<.35))):
        v=sn[cut];out[nm]=dict(n=int(len(v)),sn_med=round(np.median(v),1),sn16=round(np.percentile(v,16),1),sn84=round(np.percentile(v,84),1),frac_below_target=round((v<=sn[it]).mean(),3),frac_sn_lt3=round((v<3).mean(),3))
    # flux-ratio calibration: median flux vs magnitude in bins -> magnitude for the target by inverse interpolation
    B=[];
    for c in np.arange(17.6,21,.2):
        v=F[base&(abs(G[b]-c)<.15)];B.append((c,np.median(v),1.4826*np.median(abs(v-np.median(v))),len(v)))
    B=np.array(B);f=np.minimum.accumulate(B[:,1]);out["target_mag"]=round(float(np.interp(-F[it],-f,B[:,0])),2);out["expected"]=round(m0,2)
    sel=base&(abs(G[b]-m0)<.4);mg=np.array([np.interp(-z,-f,B[:,0]) for z in F[sel]])-G[b][sel];out["comp_scatter_mag"]=round(1.4826*np.median(abs(mg-np.median(mg))),2);dmT=out["target_mag"]-m0;out["dmag"]=round(dmT,2);out["frac_comps_as_faint"]=round((mg>=dmT).mean(),3);out["n"]=int(sel.sum())
    cc=np.polyfit(col[sel],np.clip(mg,-1.5,1.5),1);out["colour_slope"]=round(cc[0],2);res[lab]=out;print(json.dumps(out,default=float))
json.dump(res,open("plate_controls.json","w"),indent=1,default=float)
