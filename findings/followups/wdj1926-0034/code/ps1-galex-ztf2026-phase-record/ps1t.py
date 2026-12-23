import numpy as np,pandas as pd
from tim import *
from tim2 import basis
T=pd.read_csv('ps1_epochs.csv');T=T[((T.fwhm<1.7)&(T.sc<.05))&(T.e<.15)].reset_index(drop=True);print(len(T),T.band.value_counts().to_dict())
def ps1(scale='tai',floor=.02,bands='griz'):
    B={}
    for b in bands:
        g=T[T.band==b];f=10**(-.4*(g.m-g.m.median()));e=.921*f*np.hypot(np.hypot(g.e,g.sc),floor);y=f-np.average(f,weights=e**-2.);B['PS1 '+b]=(g['bjd_'+scale].values-T0,y.values,e.values,np.zeros(len(g),int))
    return B
def fitph(B,ph,free=True,S=1):
    G=np.zeros((2,2));v=np.zeros(2);n=0;c0=0
    for k,q in B.items():
        X,y=basis(q,ph(q[0]),1);G+=X@X.T;v+=X@y;n+=len(y);c0+=(y**2).sum()
    c=np.linalg.solve(G,v);return v@c,np.hypot(*c),np.arctan2(c[1],c[0])/2/np.pi,c0,n
P=dict(ztfquad=(.0087,.7473,0),ztfatlasquad=(.0176,.7339,0),allquad=(.0948,.6067,0),cubic=(.0072,.5974,.2093))
mk=lambda p:(lambda t:289.631*t+p[0]*1e-3*t+.5*p[1]*1e-6*t*t+p[2]*1e-9*t**3/6)
if __name__=='__main__':
    for sc in ('tai','utc'):
        B=ps1(sc)
        for k,p in P.items():
            r=fitph(B,mk(p));print(sc,k,'dchi2 %.1f amp %.3f phase %.3f chi0 %.0f n %d'%r)
    B=ps1()
    # free local frequency & fdot about t=-3400 (2011.1)
    F=np.arange(289.620,289.640,1e-5);t0=-3300.
    best=[]
    for fd in np.arange(-1e-6,2.01e-6,1e-7):
        for f in F: best.append((fitph(B,lambda t:f*(t-t0)+.5*fd*(t-t0)**2)[0],f,fd))
    best.sort(reverse=True);print(best[:12])
    for k,p in P.items(): print(k,'freq at t0',289.631+p[0]*1e-3+p[1]*1e-6*t0+.5*p[2]*1e-9*t0**2)
