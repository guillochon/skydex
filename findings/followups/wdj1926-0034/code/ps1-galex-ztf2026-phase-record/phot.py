"""Forced PSF photometry of the star and its field on Pan-STARRS warps, ZTF and PTF cutouts."""
import glob,os,sys,pandas as pd,numpy as np
from multiprocessing import Pool
from astropy.io import fits
from forced import *
RA,DE=291.701279,-0.5682
def one(f):
    try:H=fits.getheader(f);d=fits.getdata(f).astype(float)
    except Exception:return f,'unreadable'
    s=f.replace('\\','/').split('/')[0];bn=os.path.basename(f)
    w=WCS(H);x,y=w.all_world2pix(RA,DE,0)
    if s=='warps':mj=H['MJD-OBS'];b=bn.split('.wrp.')[1][0];pix,rg,sat=.25,(15.3,19.0),None;h=480
    elif s=='ztfim':mj,b=bn.split('_')[:2];mj=float(mj);pix,rg,sat=1.012,(13.8,17.2),.8*H.get('SATURATE',6e4);h=150
    else:mj=float(bn.split('_')[0]);b='R';pix,rg,sat=1.01,(14.5,17.5),4e4;h=180
    x0,y0=max(0,int(x)-h),max(0,int(y)-h);d=d[y0:int(y)+h,x0:int(x)+h];w=w[y0:int(y)+h,x0:int(x)+h]
    if min(d.shape)<100:return f,'small'
    try:r=measure(d,w,mj if s!='warps' else mj,pix,psfrange=rg,satur=sat)
    except Exception as e:return f,str(e)[:80]
    if r is None:return f,'few psf stars'
    T,fw,n,off=r;T=T[(T.g<18.5)|(T.sid==SID)].copy();T['file']=bn;T['mjd']=mj;T['band']=b;T['fwhm']=fw;T['npsf']=n;T['exp']=H.get('EXPTIME',H.get('EXPOSURE'));T['off']=np.hypot(*off);return f,T
if __name__=='__main__':
    F=sorted(glob.glob(sys.argv[1]+'/*.fits'));L=int(sys.argv[2]) if len(sys.argv)>2 else None
    with Pool(3) as p:R=p.map(one,F[:L],chunksize=2)
    bad=[(os.path.basename(f),t) for f,t in R if isinstance(t,str)];print(len(R),'failed',len(bad),bad[:8])
    A=pd.concat([t for _,t in R if not isinstance(t,str)]);A.to_csv(f'phot_{sys.argv[1]}.csv',index=False);s=A[A.sid==SID];print(s[['mjd','band','flux','err','fwhm','npsf','cov','off']].describe().to_string())
