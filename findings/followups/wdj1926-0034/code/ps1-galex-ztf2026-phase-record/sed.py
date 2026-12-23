"""Blackbody + dust fit to phase-corrected magnitudes; what radius, distance, luminosity and red companion are allowed."""
import numpy as np,json
h,k,c=6.626e-27,1.381e-16,2.998e10;Rs=6.957e10;pc=3.0857e18;sig=5.67e-5
L=np.array([2316,4810,6170,7520,8660])*1e-8
m=np.array([20.7,19.84,19.94,20.15,20.35]);e=np.array([.38,.06,.08,.07,.13])
# extinction per E(B-V)_SF11 (F99, Rv=3.1): PS1 from Schlafly & Finkbeiner 2011 rescaled to E(B-V)_true=.86 E_SFD; NUV 8.2*.86-type range handled as error
A=np.array([8.0,3.69,2.64,1.97,1.54])
def bb(T): nu=c/L;return -2.5*np.log10(np.pi*2*h*nu**3/c**2/(np.exp(h*nu/k/T)-1))-48.6
if __name__=='__main__':
    Ts=np.geomspace(1e4,2e5,120);E=np.linspace(0,.30,31);X=np.zeros((len(Ts),len(E)));TH=X.copy()
    for i,T in enumerate(Ts):
        for j,E0 in enumerate(E):
            d=m-bb(T)-A*E0;w=1/(e**2+np.array([.15*E0*8/2,0,0,0,0])**2);z=(d*w).sum()/w.sum();X[i,j]=((d-z)**2*w).sum();TH[i,j]=10**(-.2*z)  # R/d
    print('best chi2',X.min().round(2),'T',Ts[X.argmin()//len(E)].round(0),'E',E[X.argmin()%len(E)])
    out={}
    for E0 in (.0,.10,.15,.20,.25,.29):
        j=np.abs(E-E0).argmin();x=X[:,j];i=x.argmin();ok=Ts[x<x[i]+2.71]
        s=[]
        for T0 in (ok.min(),Ts[i],ok.max()):
            ii=np.abs(Ts-T0).argmin();s.append((round(T0),['%.4f'%(TH[ii,j]*d*1e3*pc/Rs) for d in (1,)][0]))
        print('E %.2f chi2 %.1f T best %.0f range %.0f-%.0f ; R/Rsun per kpc'%(E0,x[i],Ts[i],ok.min(),ok.max()),s)
    jj=np.abs(E-.25).argmin()
    for T0 in (2e4,2.5e4,3e4,4e4,6e4,1e5):
        i=np.abs(Ts-T0).argmin();r=TH[i,jj]*1e3*pc/Rs;print('T %.0f E=.25 chi2 %.1f R=%.4f d_kpc Rsun; Lbb %.2e d^2 erg/s; NUV pred %.2f'%(T0,X[i,jj],r,4*np.pi*(r*Rs)**2*sig*T0**4,(bb(T0)+A*.25-5*np.log10(TH[i,jj]))[0]),end='')
        print(' | d for WD .6 (R .0145): %.2f kpc; He WD R=.03: %.2f; HG-BLAP R=.07: %.2f kpc'%(.0145/r,.03/r,.07/r))
