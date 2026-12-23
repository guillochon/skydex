"""Aperture photometry of J0738 on ZTF science-image cutouts, relative to field stars, with SDSS galaxies in the same cutouts as controls."""
import csv,os,io,requests,numpy as np,pandas as pd,warnings;warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits;from astropy.wcs import WCS
ra0,de0=114.704622,36.48292;c=np.cos(np.radians(de0))
def sample():
    if not os.path.exists('zcut/sdss.csv'):
        q="select p.ra,p.dec,p.type,p.modelMag_g g,p.modelMag_r r,p.petroR50_r r50 from photoprimary p join dbo.fGetNearbyObjEq(114.704622,36.48292,4.6) n on n.objid=p.objid where p.modelMag_r<20.4 and p.modelMag_r>14.5"
        open('zcut/sdss.csv','w').write(requests.get('https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',params=dict(cmd=q,format='csv'),timeout=60).text)
    s=pd.read_csv('zcut/sdss.csv',comment='#');s['x']=(s.ra-ra0)*c*3600;s['y']=(s.dec-de0)*3600;s=s[(abs(s.x)<195)&(abs(s.y)<195)]
    s=s[[(np.hypot(s.x-s.x[i],s.y-s.y[i])<6).sum()==1 for i in s.index]].reset_index(drop=True)
    st=s[(s.type==6)&(s.r<18.5)];ga=s[(s.type==3)&(s.r<20.2)&(np.hypot(s.x,s.y)>5)]
    return st,ga,np.vstack([[(ra0,de0)],ga[['ra','dec']].values,st[['ra','dec']].values])
def phot(a):
    l,A=a;f=f"zcut/{l['file']}.fits"
    if not os.path.exists(f) or os.path.getsize(f)<300000:return None
    try:h=fits.open(f)[0];im=h.data.astype(float)
    except Exception:return None
    xs,ys=WCS(h.header).all_world2pix(A[:,0],A[:,1],0);o=np.full((len(A),2),np.nan);yy,xx=np.mgrid[-14:15,-14:15]
    for i,(u,v) in enumerate(zip(xs,ys)):
        iu,iv=int(round(u)),int(round(v))
        if min(iu,iv)<14 or iu>=im.shape[1]-14 or iv>=im.shape[0]-14:continue
        q=im[iv-14:iv+15,iu-14:iu+15];r=np.hypot(xx-(u-iu),yy-(v-iv));b=q[(r>9)&(r<14)];m=np.median(b);sd=1.4826*np.median(abs(b-m));m=np.median(b[b<m+2.5*sd])
        for k,ap in enumerate((3.,5.)):o[i,k]=(np.clip(ap/1.012+.5-r,0,1)*(q-m)).sum()
    return float(l['jd']),l['filt'],float(l['seeing']),o
if __name__=='__main__':
    st,ga,A=sample();ng=len(ga);L=[(l,A) for l in csv.DictReader(open('zcut/list.csv'))]
    with ProcessPoolExecutor(3) as ex:R0=[r for r in ex.map(phot,L,chunksize=10) if r]
    print('images',len(R0),'stars',len(st),'galaxies',ng);W=open('zcut/zimg_out.csv','w');W.write('filter,aperture_arcsec,year,n,excess_uJy,err_uJy,control_median_uJy,control_sd_uJy\n')
    bins=[(2018,2018.6),(2018.6,2019.05),(2019.05,2019.5),(2019.5,2019.9),(2019.9,2020.1),(2020.1,2020.25),(2020.25,2020.45),(2020.45,2020.85),(2020.85,2021.5),(2021.5,2022.5),(2022.5,2023.6)]
    for F in('zg','zr'):
        R=[r for r in R0 if r[1]==F];O=np.array([r[3] for r in R]);yr=(np.array([r[0] for r in R])-2451545)/365.25+2000;se=np.array([r[2] for r in R])
        for k,ap in((0,3),(1,5)):
            X=O[:,:,k];S=X[:,1+ng:];S=S/np.nanmedian(S,0);zp=np.nanmedian(S,1);good=(1.4826*np.nanmedian(abs(S-zp[:,None]),1)/zp<.08)&np.isfinite(zp)
            cal=np.nanmedian(np.nanmedian(X[good][:,1+ng:]/zp[good][:,None],0)/10**(-.4*((st.g if F=='zg' else st.r).values-23.9)));Y=X[:,:1+ng]/zp[:,None]/cal
            late=good&(yr>2020.9);D=np.full_like(Y,np.nan) # linear seeing term fitted after 2020.9 only
            for i in range(1+ng):
                v=late&np.isfinite(Y[:,i])
                if v.sum()>10:D[:,i]=Y[:,i]-np.polyval(np.polyfit(se[v],Y[v,i],1),se)
            print(F,ap,'good',good.sum(),'late flux %.0f'%np.nanmedian(Y[late,0]))
            for lo,hi in bins:
                v=good&(yr>=lo)&(yr<hi)
                if v.sum()<3:continue
                g=np.nanmedian(D[v],0);e=1.2533*1.4826*np.nanmedian(abs(D[v,0]-g[0]))/np.sqrt(v.sum());cs=g[1:][np.isfinite(g[1:])];sd=1.4826*np.median(abs(cs-np.median(cs)))
                W.write(f'{F},{ap},{yr[v].mean():.3f},{v.sum()},{g[0]:.2f},{e:.2f},{np.median(cs):.2f},{sd:.2f}\n')
                if ap==3:print('  %.2f n %d  %+.1f+-%.1f  ctl %+.1f sd %.1f'%(yr[v].mean(),v.sum(),g[0],e,np.median(cs),sd))
