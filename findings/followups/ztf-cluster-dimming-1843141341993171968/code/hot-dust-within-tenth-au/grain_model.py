"""Mie grains (approximate optical constants): colour of the dimming, W1/W2 temperature, equilibrium distance and period for each grain size"""
import numpy as np
from scipy.optimize import brentq
def mie(x,m):
    N=int(x+4*x**(1/3)+2);mx=m*x;nn=int(max(N,abs(mx))+16);D=np.zeros(nn+1,complex)
    for n in range(nn,0,-1): D[n-1]=n/mx-1/(D[n]+n/mx)
    p0,p1=np.cos(x),np.sin(x);c0,c1=-np.sin(x),np.cos(x);x1=p1-1j*c1;qs=qe=0
    for n in range(1,N+1):
        p=(2*n-1)*p1/x-p0;c=(2*n-1)*c1/x-c0;xi=p-1j*c
        a=((D[n]/m+n/x)*p-p1)/((D[n]/m+n/x)*xi-x1);b=((m*D[n]+n/x)*p-p1)/((m*D[n]+n/x)*xi-x1)
        qs+=(2*n+1)*(abs(a)**2+abs(b)**2);qe+=(2*n+1)*(a+b).real;p0,p1,c0,c1,x1=p1,p,c1,c,xi
    return 2*qe/x**2,2*(qe-qs)/x**2
OC={"olivine-like":([.3,.5,1,2,3.4,4.6,8,10,12,18,30],[1.8,1.8,1.8,1.8,1.78,1.74,1.35,1.6,1.95,1.7,2.4],[.3,.1,.06,.03,.02,.025,.15,1.,.8,.95,.8]),"amorphous carbon":([.3,.5,1,2,3.4,4.6,8,10,12,18,30],[1.6,1.9,2.2,2.5,2.8,3.1,3.7,4,4.2,5,6.3],[.6,.7,.8,1.,1.2,1.4,1.9,2.1,2.3,2.9,4])}
lam=np.geomspace(.3,30,60);B=lambda l,T:l**-5/np.expm1(14387.8/l/T)
R=.62;M=.63;Ts=4060;f=(912.9,501.8);e=(1120.6,770.3);se=(25.7,21.);rng=np.random.default_rng(0)
import sys
for name,(l0,n0,k0) in OC.items():
    print(name)
    for a in(.05,.1,.15,.2,.3,.5,.8,1.5,5.):
        sz=a*np.exp(.35*np.linspace(-2,2,7));w=np.exp(-.5*np.linspace(-2,2,7)**2)*sz**2
        def Q(l):
            m=complex(np.interp(np.log(l),np.log(l0),n0),np.interp(np.log(l),np.log(l0),k0));q=np.array([mie(2*np.pi*s/l,m) if 2*np.pi*s/l<150 else (2,1) for s in sz]);return (q*w[:,None]).sum(0)/w.sum()
        qg,qr,q1,q2=Q(.482),Q(.65),Q(3.35),Q(4.60);qa=np.array([Q(l)[1] for l in lam]);tr=.35;k1,k2=tr*q1[0]/qr[0],tr*q2[0]/qr[0]
        T=[]
        for i in range(1500):
            x1=e[0]+rng.normal()*se[0]-f[0]*10**(-.4*k1);x2=e[1]+rng.normal()*se[1]-f[1]*10**(-.4*k2);rt=x1/x2*q2[1]/q1[1]
            h=lambda T:(4.6/3.35)**3*np.expm1(14387.8/4.6/T)/np.expm1(14387.8/3.35/T)-rt
            if h(200)*h(9000)<0: T.append(brentq(h,200,9000))
        T=np.array(T);P=[]
        for t in np.percentile(T,[50,16,84]):
            ab=np.trapezoid(qa*B(lam,Ts),lam);em=np.trapezoid(qa*B(lam,t),lam);r=R*.00465*np.sqrt(ab/em)/2;P+=[t,r,365.25*(r**3/M)**.5]
        print("a %.2f um Ag/Ar %.2f  AW1/Ar %.2f T %.0f [%.0f,%.0f] r %.4f AU P %.2f [%.2f,%.2f] d"%(a,qg[0]/qr[0],q1[0]/qr[0],P[0],P[3],P[6],P[1],P[2],P[8],P[5]))
