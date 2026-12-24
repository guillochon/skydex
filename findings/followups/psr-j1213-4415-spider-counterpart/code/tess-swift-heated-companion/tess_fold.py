"""TESS: recover the period from 200-s/600-s/1800-s cutouts by pixel regression on phase and by periodogram; blank-pixel controls."""
import numpy as np,glob,warnings;warnings.filterwarnings('ignore')
from astropy.io import fits;from astropy.wcs import WCS;from astropy.timeseries import LombScargle
P0,T0=0.242309971,57500.186179;ra,de=183.49266,-44.25691
R=[]
import sys
for f in ["tess/%s.fits"%s for s in sys.argv[1:]]:
    h=fits.open(f);d=h[1].data;hd=h[1].header;ok=(d['QUALITY']==0)&np.isfinite(d['FLUX']).all((1,2))&(d['TIME']>0);t=d['TIME'][ok]+hd['BJDREFI']+hd['BJDREFF']-2400000.5;F=d['FLUX'][ok].astype(float)
    w=WCS(h[2].header);x,y=w.all_world2pix([[ra,de]],0)[0];n=F.shape[1];cad=np.median(np.diff(t))
    # background-ish systematics: PCA of all pixels >3 px from the target, plus slow trend by running median
    yy,xx=np.mgrid[:n,:n];far=np.hypot(xx-x,yy-y)>3.2;med=np.median(F,0);A=(F-med)
    good=np.ones(len(t),bool);bg=np.median(A[:,far],1);s=1.48*np.median(abs(bg-np.median(bg)));good=abs(bg-np.median(bg))<6*s;t,A=t[good],A[good]
    # high-pass: subtract 0.9 d boxcar mean by segment-wise cubic spline knots 0.5 d would eat signal; use 0.7 d knots
    k=np.arange(t[0],t[-1],.7);B=np.exp(-.5*((t[:,None]-k)/.45)**2);B=np.column_stack([B,np.ones(len(t))])
    Q,_=np.linalg.qr(B);A=A.reshape(len(t),-1);A=(A-Q@(Q.T@A)).reshape(-1,n,n)
    U,S,V=np.linalg.svd(A[:,far],full_matrices=False);U=U[:,:8];A=A.reshape(len(t),-1);A=(A-U@(U.T@A)).reshape(-1,n,n)
    ex=np.abs(A[:,far]).mean(1);g=ex<np.median(ex)*2.5;t,A=t[g],A[g]
    ph=2*np.pi*(t-T0)/P0;D=np.column_stack([np.cos(ph),np.sin(ph),np.ones(len(t))]);c=np.linalg.lstsq(D,A.reshape(len(t),-1),rcond=None)[0].reshape(3,n,n);sig=A.std(0)/np.sqrt(len(t)/2)
    lc=np.zeros(len(t));W=np.exp(-.5*((xx-x)**2+(yy-y)**2)/.8**2);lc=(A*W).sum((1,2))/(W**2).sum()
    fr=np.linspace(1,12,60000);pw=LombScargle(t,lc).power(fr,method='fast',assume_regular_frequency=True);b=fr[pw.argmax()]
    cc=np.linalg.lstsq(D,lc,rcond=None)[0];e=lc.std()/np.sqrt(len(t)/2);am=np.hypot(*cc[:2]);phs=np.arctan2(cc[1],cc[0])/2/np.pi
    print(f[5:9],'cad %.0fs n=%d pix(%.2f,%.2f)'%(cad*86400,len(t),x,y),'peak f=%.4f (P=%.5f h; expected f %.4f)'%(b,24/b,1/P0),'pow %.4f'%pw.max(),'amp %.2f+-%.2f e/s phase of max %+.3f+-%.3f'%(am,e,phs,e/am/2/np.pi))
    m=c[0]/sig;j=np.unravel_index(np.hypot(c[0],c[1]).argmax(),(n,n));print('   strongest pixel',j[::-1],np.round(np.hypot(c[0],c[1])[j],2))
    np.savez('out/tess_%s.npz'%f[5:9],t=t,lc=lc)
