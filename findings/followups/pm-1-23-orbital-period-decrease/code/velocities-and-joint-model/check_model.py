"""Analytic checks of binary_model.py."""
from binary_model import *; from binary_model import _pot,_b,_z; import time
from scipy.integrate import quad
p=np.arange(100)/100.
binary(p,.25,1.2,.8,.7,35e3,40e3); t=time.time(); binary(p,.25,1.2,.8,.7,35e3,40e3); print('time %.3f s'%(time.time()-t))
q=.25; o1,xL=omfill(q,1.3); print('contact frames: pot at a point, star2 frame %.6f vs transformed %.6f'%(_pot(.6,.1,.2,1/q),_pot(.4,.1,.2,q)/q+(q-1)/(2*q)))
for q in(.2,.5,1,4):
    S=mesh(q,omfill(q,1.)[0],lag1(q),60); V=(S[:,6]*(S[:,:3]*S[:,3:6]).sum(1)).sum()/3; Q=1/q; print('q',q,'R_vol %.4f Eggleton %.4f'%((3*V/4/np.pi)**(1/3),.49*Q**(2/3)/(.6*Q**(2/3)+np.log(1+Q**(1/3)))))
F,V,_,_=binary(np.array([.0,.25,.5,.75]),.25,np.pi/2,.3,.3,35e3,35e3,alb=0); print('V1',V.round(3),'expect 0,-.2,0,.2')
# spherical total/annular eclipse: small stars, no heating; analytic central depth with linear LD
F,V,R1,R2=binary(np.array([0.,.25,.5]),1e-3 if False else .25,np.pi/2,.35,.3,35e3,45e3,waves=(5510.,),alb=0,beta=0,nt=100); k=R2/R1; u=.25; fr=2*quad(lambda r:(1-u*(1-np.sqrt(1-r*r)))*r,0,k)[0]/(1-u/3) if k<1 else 1
print('R1 %.4f R2 %.4f'%(R1,R2),'eclipsed fraction of star 1: model %.4f analytic %.4f'%(1-F[0][0][0]/F[0][0][1],fr)); r=np.pi*np.array([R1,R2])**2*(1-u/3)*planck(np.array([35e3,45e3]),5510.); print('out-of-eclipse flux', F[0][0][1],r[0],F[0][1][1],r[1])
# ellipsoidal amplitude: Morris 1985 leading term, a = 0.15 (15+u)(1+g)/(3-u) (R/a)^3 q sin^2 i  (semi-amplitude, mag*...)
for f in(.4,.6):
    F,V,R1,_=binary(p,1.,1.2,f,.05,35e3,35e3,waves=(5510.,),alb=0,beta=0,nt=80); y=F[0][0]/F[0][0].mean(); c2=2*np.mean(y*np.cos(4*np.pi*p)); print('ellipsoidal f',f,'model %.5f'%c2,'Morris %.5f'%(-.15*(15+u)/(3-u)*R1**3*np.sin(1.2)**2))
# wind column vs numerical integral
print('wind col',[(b,z,round(float(TAB[abs(_b-b).argmin(),abs(_z-z).argmin()]),4),round(quad(lambda s:1/(np.hypot(b,s)*(np.hypot(b,s)-1+.02)),z,14,limit=200)[0],4)) for b,z in((1.5,-6),(2,0),(5,-6))])
# mesh convergence for a realistic case
R={}
for nt in(24,36,60,100): F,V,_,_=binary(p,.25,1.2,.95,.95,35e3,50e3,nt=nt); y=F[1][0]+F[1][1]; R[nt]=-2.5*np.log10(y/y.max())
print('mesh err (mag, max) vs nt=100:',{n:round(float(abs(R[n]-R[100]).max()),4) for n in(24,36,60)})
