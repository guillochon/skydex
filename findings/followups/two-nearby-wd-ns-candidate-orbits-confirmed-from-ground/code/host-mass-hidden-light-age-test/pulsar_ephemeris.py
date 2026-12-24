"""Pulsar-search ephemeris: node crossing times, projected semi-major axes and Doppler terms (bootstrap errors)."""
import numpy as np,json,datetime
from refit_orbit import *
from white_dwarf_fit import m2
JD0=2457936.875-2400000.5  # 2017.5 (TCB) as MJD
rng=np.random.default_rng(3);out={}
for n,P,bias,col,M1 in(('A',(921.81,.0523,-.9219),.0544,0,(('H',.804),('He',.722),('trace',.63))),('B',(274.184,.0292,-.835),.0657,1,(('phot',.677),('spec',.751)))):
    d=load(f'raw/{n}_EPOCH_ASTROMETRY.csv');jit=.019 if n=='A' else .016
    p0=(P[0]/365.25,P[1],P[2]);_,z=solve(d,p0,col,jit);d=d[abs(z)<5]
    def node(x):   # times of the two nodes (radial-velocity extremes) near 2027.5
        b=solve(d,x,col,jit)[0];a,i,w,O=camp(b);r=[]
        for u in(0,np.pi):
            nu=u-w;E=2*np.arctan2(np.sqrt(1-x[1])*np.sin(nu/2),np.sqrt(1+x[1])*np.cos(nu/2));t=x[2]+x[0]*(E-x[1]*np.sin(E))/2/np.pi;r.append(t+x[0]*np.ceil((9.5-t)/x[0]))
        return np.sort(r),i
    t0,i=node(p0);B=[]
    for _ in range(60):
        q=d[rng.integers(0,len(d),len(d))];r=least_squares(lambda x:solve(q,(x[0],abs(x[1]),x[2]),col,jit)[1],p0,x_scale=(.01,.02,.05),max_nfev=30).x
        s=d;d=q;v,_=node((r[0],abs(r[1]),r[2]));d=s;B.append([min(abs(v-t)*1. ) if 0 else v[np.argmin(abs(v-t))]-t for t in t0])
    e=1.48*np.median(abs(np.array(B)),axis=0)*365.25
    dt=lambda t:(datetime.datetime(2017,7,2,9)+datetime.timedelta(days=(t-2017.5+2017.5)*365.25)).strftime('%Y-%m-%d')
    print(n,'node passages (extreme velocity):',[(dt(t),'+-%.1f d'%s,'MJD %.1f'%(JD0+t*365.25)) for t,s in zip(t0,e)],'half period %.1f d'%(p0[0]*182.625))
    f=.629 if n=='A' else .549
    for lab,m in M1:
        M2=m2(f,m);Mt=m+M2;a=(Mt*p0[0]**2)**(1/3);si=np.sin(np.radians(i)) ;Ps=p0[0]*3.15576e7;AU=1.495978707e8
        a2=a*m/Mt;K2=2*np.pi*a2*AU*si/Ps/np.sqrt(1-p0[1]**2);K1=K2*M2/m;x=a2*AU*si/299792.458;acc=2*np.pi*K2*1e3/Ps
        print('  host',lab,m,'M2 %.3f a %.3f AU K1 %.2f K2 %.2f km/s x=a2 sini/c %.1f lt-s; max line-of-sight accel %.2e m/s2; dP/P across orbit +-%.1e; drift bins 1 h 100 Hz %.2e'%(M2,a,K1,K2,x,acc,K2/299792.458,acc*3600**2*100/2.998e8))
