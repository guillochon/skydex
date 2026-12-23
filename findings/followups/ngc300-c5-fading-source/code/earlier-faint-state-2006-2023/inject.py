"""Artificial-star test: add an EMPIRICAL star (median of bright isolated stars on the same CCD) of known flux at c5's position and refit the whole
scene. usage: inject.py file band flux_uJy"""
import warnings;warnings.filterwarnings('ignore')
import shutil,sys,os,json,numpy as np
import scene_fit as sc
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter,shift
from astropy.stats import mad_std
f,band,rad=sys.argv[1:4];rad=float(rad);h=fits.open(f);i=next(k for k,e in enumerate(h) if e.header.get('NAXIS')==2);D=h[i].data.astype(float);W=WCS(h[i].header)
b0=sc.run(f,band,rad);a=b0['a'];sx,sy=b0['reg'][:2];s=np.sqrt(abs(np.linalg.det(W.pixel_scale_matrix)))*3600
x,y=[float(v) for v in W.all_world2pix(sc.RA,sc.DE,0)];x+=sx;y+=sy;R=int(5/s)
bg=np.nanmedian(D);sd=mad_std(D[np.isfinite(D)]);mx=maximum_filter(np.nan_to_num(D),2*R+1);yy,xx=np.nonzero((D==mx)&(D>bg+60*sd)&(D<bg+.5*np.nanpercentile(D,99.999)))
g=np.mgrid[-R:R+1,-R:R+1];r=np.hypot(*g);T=[]
for X,Y in zip(xx,yy):
    if not(R+2<X<D.shape[1]-R-3 and R+2<Y<D.shape[0]-R-3):continue
    c=D[Y-R:Y+R+1,X-R:X+R+1];
    if not np.isfinite(c).all():continue
    c=c-np.median(c[r>.85*R]);p=np.maximum(c,0);k=r<1.2/s;cx,cy=(c*g[1])[k].sum()/c[k].sum(),(c*g[0])[k].sum()/c[k].sum()
    if abs(cx)>1 or abs(cy)>1:continue
    c=shift(c,(-cy,-cx),order=3);T.append(c/c[r<.8*R].sum())
T=np.array(T);pk=T[:,R,R];q=abs(pk-np.median(pk))<2*mad_std(pk);P=np.median(T[q],0);P/=P[r<.8*R].sum()
out=dict(file=os.path.basename(f),band=band,npsf=int(q.sum()),base=(3.8197+b0['pair'][0]),blank=b0['blank'],tests=[])
for F in (2.,):
    E=D.copy();X0,Y0=int(round(x)),int(round(y));E[Y0-R:Y0+R+1,X0-R:X0+R+1]+=a*F*shift(P,(y-Y0,x-X0),order=3)
    h[i].data=E.astype('f4');t=f'results/_inj_{os.getpid()}.fits';fits.PrimaryHDU(h[i].data,h[i].header).writeto(t,overwrite=True);w=os.path.basename(f)[:-5];tq=f'dq/_inj_{os.getpid()}.fits';os.path.exists(f'dq/{w}.fits') and shutil.copy(f'dq/{w}.fits',tq);o=sc.run(t,band,rad);os.remove(t);os.path.exists(tq) and os.remove(tq)
    out['tests'].append((F,round(o['pair'][0]-b0['pair'][0],3),round(o['now']-b0['now'],3)))
print(json.dumps(out),flush=True);open('results/inject.jsonl','a').write(json.dumps(out)+'\n')
