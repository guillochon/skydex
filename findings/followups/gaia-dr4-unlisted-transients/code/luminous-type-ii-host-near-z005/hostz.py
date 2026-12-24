import csv,glob,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as p
from scipy.optimize import nnls
from scipy.ndimage import gaussian_filter1d
R=list(csv.DictReader(open('spx2.csv')));g=lambda k:np.array([float(r[k]) for r in R])
l,dl,G,eG,S,eS,cov,c2=map(g,('lam','dl','gal','egal','star','estar','cov','c2'));s=np.sqrt(np.maximum(c2,1));eG*=s;eS*=s;cov*=s**2
ok=(c2<2.5)
# smooth star SED: free polynomial in log-log (fit in flux space, robust)
from scipy.optimize import least_squares
x=np.log(l/2);f=lambda q,x:np.exp(np.polyval(q,x))
q=least_squares(lambda q:(f(q,x[ok])-S[ok])/eS[ok],[0,-.5,-1,np.log(400)],loss='soft_l1').x;Sm=f(q,x)
print('star at .9,1.6,3.4:',f(q,np.log(np.array([.9,1.6,3.4])/2)).round(0),'LS z,W1',132.3*3.631,41.03*3.631)
Gf=G-cov/eS**2*(S-Sm);eF=np.sqrt(np.maximum(eG**2-cov**2/eS**2,0)+(0.03*Gf*0+15)**2)
print('median err free/tied (<1.1um)',np.median(eG[l<1.1]).round(1),np.median(eF[l<1.1]).round(1))
np.save('hostspec.npy',np.array([l,dl,Gf,eF,ok]))
import sys
TT=[]
for i in range(1,13):
    a=np.loadtxt(f'tpl/f{i:03d}.dat');TT.append((a[:,0]/1e4,a[:,1]*a[:,0]**2)) # fnu
bands={'g':(.4826,.135,97.59),'r':(.6432,.142,152.0),'i':(.7826,.142,185.9),'z':(.9178,.15,199.2)}
def model(z,ls=None):
    A=[]
    for w,fn in TT:
        fn=fn/np.interp(1.0,w,fn);cum=np.concatenate([[0],np.cumsum((fn[1:]+fn[:-1])/2*np.diff(w))]);C=lambda a:np.interp(a/(1+z),w,cum)
        bb=[(C(c+d/2)-C(c-d/2))/d*(1+z) for c,d,_ in bands.values()]
        # SPHEREx bandpass: gaussian FWHM=dl -> 3 sub-boxes
        sp=0
        for o,wt in((-.5,.24),(0,.52),(.5,.24)):
            c=l+o*dl;d=.55*dl;sp=sp+wt*(C(c+d/2)-C(c-d/2))/d*(1+z)
        A.append(np.r_[bb,sp])
    return np.array(A).T
def run(mask,phot=True,ferr=.04,zs=np.arange(0,.30,.003)):
    y=np.r_[[v[2]*3.631 for v in bands.values()],Gf];out=[]
    e=np.r_[[.03*v[2]*3.631 for v in bands.values()],np.sqrt(eF**2+(ferr*Gf)**2*0+(ferr*600)**2*0)];m=np.r_[[phot]*4,mask]
    # free relative scale between LS total mags and SPHEREx (aperture differences)
    for z in zs:
        A=model(z);best=1e9
        for sc in np.arange(.85,1.151,.025):
            B=A.copy();B[4:]*=sc;c,r=nnls(B[m]/e[m][:,None],y[m]/e[m]);r=r**2+((sc-1)/.07)**2
            if r<best:best=r;bc=(sc,B@c)
        out.append((best,bc))
    return zs,np.array([o[0] for o in out]),out,(y,e,m)
fig,ax=p.subplots(3,1,figsize=(13,13))
for n,mk,ph in(('all',ok,1),('phot only',ok&False,1),('SPHEREx only',ok,0),('SPHEREx <1.12um',ok&(l<1.12),0),('SPHEREx 3-3.8',ok&(l>3)&(l<4.0),0),('all, no >3um',ok&(l<3),1)):
    zs,c,out,_=run(mk,bool(ph));i=c.argmin();P=np.exp(-.5*(c-c.min()));P/=P.sum()
    print('   range dchi2<1',zs[c<c.min()+1][[0,-1]],'<4',zs[c<c.min()+4][[0,-1]],'<9',zs[c<c.min()+9][[0,-1]]);print(f"{n:18s} N={mk.sum()+4*ph} zbest={zs[i]:.3f} chi2={c[i]:.1f} dchi2 z=.036:{np.interp(.037,zs,c)-c.min():.1f} .0737:{np.interp(.0737,zs,c)-c.min():.1f} .091:{np.interp(.091,zs,c)-c.min():.1f} .138:{np.interp(.138,zs,c)-c.min():.1f} .172:{np.interp(.1722,zs,c)-c.min():.1f}")
    ax[0].plot(zs,c-c.min(),label=n)
    if n=='all':
        k=np.argsort(l);B=np.arange(.74,5,.03)
        for a in ax[1:]:
            for b in B:
                j=ok&(abs(l-b)<.015)
                if j.sum()>1:w=1/eF[j]**2;a.errorbar(b,(w*Gf[j]).sum()/w.sum(),w.sum()**-.5,fmt='ko',ms=3)
            for zz,co in((zs[i],'k'),(.036,'g'),(.072,'orange'),(.172,'m')):
                o=out[abs(zs-zz).argmin()][1][1];a.plot(l[k],o[4:][k],c=co,lw=1,label=f'z={zz:.3f}')
        ax[2].set_xlim(.74,1.15);ax[1].set_ylim(0,1200);ax[2].set_ylim(400,900);ax[1].legend()
ax[0].set_ylim(0,40);ax[0].legend();p.tight_layout();p.savefig('hostz.png',dpi=60)
