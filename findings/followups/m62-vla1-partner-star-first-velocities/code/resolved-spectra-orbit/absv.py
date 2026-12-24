"""Absolute per-visit fits. Wavelength per detector row from the pipeline's rectified (sx2) frame solution, spectra from the simple aperture."""
import numpy as np,pickle,sys
from diffrv import *
S2={v:fits.open(f'hst/{v}_sx2.fits') for v in V}
def prep(y0,h=2.0):
    # row offset of wavelength scale: match sx2 row spectrum to the aperture spectrum of the mean of visits
    E=[ext3(v,y0,h) for v in V]; row=y0+92
    from scipy.optimize import minimize_scalar
    off=[]
    for (wl,f,e,p),v in zip(E,V):
        hd=S2[v][1].header; w2=hd['CRVAL1']+(np.arange(1201)+1-hd['CRPIX1'])*hd['CD1_1']; g=np.nansum(S2[v][1].data[row-2:row+3].astype(float),0)
        m=(wl>4100)&(wl<5500); fl=gaussian_filter1d(f,40); a=(f/fl)[m]; g=g/gaussian_filter1d(g,40)
        sh=np.arange(-6,6.01,.1); c=[np.corrcoef(a,np.interp(wl[m]+s,w2,g))[0,1] for s in sh]; off.append(sh[np.argmax(c)])
    return E,np.array(off)
def chi_curve(E,t,fw,vg,extra=0.,mask=None,pat=None,use=None,lo=3850,hi=5640,deg=9):
    wl,f,e,_=E; wl=wl+extra; m=(wl>lo)&(wl<hi)
    for q,r in masks: m&=~((wl>q)&(wl<r))
    if use is not None:m&=use(wl)
    sc=np.median(f[m]); f=f/sc;e=np.clip(e/sc,.01,None)
    if pat is not None: f=f-pat
    m&=e<.6; B=basis(wl,deg)
    good=m.copy()
    for it in range(4):
        X=[]
        for v in vg:
            y=synth(t,wl,v,fw); A=(B*y[:,None])[good]/e[good,None]; b=f[good]/e[good]; c=np.linalg.lstsq(A,b,rcond=None)[0]; X.append(((b-A@c)**2).sum())
        X=np.array(X);k=int(np.argmin(X)); y=synth(t,wl,vg[k],fw);A=(B*y[:,None]);c=np.linalg.lstsq(A[good]/e[good,None],f[good]/e[good],rcond=None)[0]; r=(f-A@c)/e
        s=1.48*np.median(np.abs(r[good])); new=m&(np.abs(r)<4*s)
        if (new==good).all(): break
        good=new
    kk=int(np.clip(k,1,len(vg)-2)); p=np.polyfit(vg[kk-1:kk+2],X[kk-1:kk+2],2); v0=-p[1]/2/p[0] if p[0]>0 else vg[k]
    n=good.sum(); rc=X.min()/n
    return X/rc,v0,rc,(f-A@c),c
if __name__=='__main__':
    o=np.argsort(T); vg=np.arange(-600,601,20.)
    for y0 in (727,816,769,944,891):
        E,off=prep(y0); ex=np.median(off); print('row',y0,'lambda offset',np.round(off[o],1),'->%.2f'%ex)
        for t,fw in (('05500-3.50',4.6),('06000-3.50',4.6)):
            tot=0;vv=[];er=[];rc=[]
            for i in range(len(V)):
                X,v0,r,_,_=chi_curve(E[i],t,fw,vg,ex); tot=tot+X; vv.append(v0);rc.append(r); k=np.where(X<X.min()+1)[0]; er.append((vg[k[-1]]-vg[k[0]])/2+5)
            vv=np.array(vv); print('  ',t,np.round(vv[o]).astype(int),'e~',np.round(np.array(er)[o]).astype(int),'rc %.1f'%np.median(rc),'med %.0f sd %.0f'%(np.median(vv),1.48*np.median(np.abs(vv-np.median(vv)))),'sum chi2min gain %.0f'%(tot.max()-tot.min()))
