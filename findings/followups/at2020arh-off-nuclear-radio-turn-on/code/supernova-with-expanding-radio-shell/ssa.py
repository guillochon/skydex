"""Self-absorbed synchrotron at each VLASS date, from the 3 GHz flux and the 2-4 GHz slope measured on that date."""
import numpy as np,json
from scipy.optimize import brentq
from astropy.cosmology import FlatLambdaCDM
C=FlatLambdaCDM(H0=70,Om0=.3)
def shape(x,p):return x**2.5*-np.expm1(-x**(-(p+4)/2))
def slope(x,p):t=x**(-(p+4)/2);return 2.5-(p+4)/2*t/np.expm1(t)
def peakx(p):
    g=np.geomspace(.5,5,4000);return g[shape(g,p).argmax()]
def sol(a,S,p,nu0=3.):
    x=brentq(lambda x:slope(x,p)-a,.03,8);n1=nu0/x;xp=peakx(p);return n1*xp,S*shape(xp,p)/shape(x,p),n1,S/shape(x,p)
def chev(F,nu,DM,z,ee=1.,eB=1.,f=.5): # Chevalier 1998 p=3; F mJy, nu GHz observed; ee/eB = energy fractions
    r=ee/eB;n=nu*(1+z);R=8.8e15*r**(-1/19)*(f/.5)**(-1/19)*(F/1e3)**(9/19)*DM**(18/19)/(n/5);B=.58*r**(-4/19)*(f/.5)**(-4/19)*(F/1e3)**(-2/19)*DM**(-4/19)*(n/5);U=B*B/8/np.pi/eB*4*np.pi/3*f*R**3;return R,B,U
if __name__=='__main__':
    rg=np.random.default_rng(3);z=.0598;D=C.luminosity_distance(z).value/(1+z) # angular-diameter-type: Chevalier uses D for F nu; corrected below
    DL=C.luminosity_distance(z).value;print('DL',DL)
    t1,t2=(59525.24-58865)/(1+z),(60489.45-58865)/(1+z);O=[]
    for i in range(20000):
        p=rg.uniform(2.2,3.2);a1=rg.normal(2.26,.37);a2=rg.normal(.83,.23);S1=rg.normal(2.25,.14);S2=rg.normal(7.06,.35)
        if not(a1<2.47 and -.9<a2<2.4):continue
        q1=sol(a1,S1,p);q2=sol(a2,S2,p);R1=chev(q1[1],q1[0],DL,z,.1,.1);R2=chev(q2[1],q2[0],DL,z,.1,.1)
        m=np.log(R2[0]/R1[0])/np.log(t2/t1)
        k=(lambda nu:q2[3]*shape(nu/q2[2],p))
        O.append((*q1[:2],*q2[:2],R1[0],R2[0],m,R1[0]/3e10/t1/86400,R2[0]/3e10/t2/86400,(R2[0]-R1[0])/(t2-t1)/86400/3e10,R2[1],R2[2],R1[2],k(1.3675),k(.8555),k(.9435)))
    O=np.array(O);print(len(O))
    for n,c in zip('nup1 Fp1 nup2 Fp2 R1 R2 m v1 v2 v12 B2 U2 U1 S1.37 S.856 S.944'.split(),O.T):print(n,['%.3g'%v for v in np.percentile(c,[2.5,16,50,84,97.5])])
