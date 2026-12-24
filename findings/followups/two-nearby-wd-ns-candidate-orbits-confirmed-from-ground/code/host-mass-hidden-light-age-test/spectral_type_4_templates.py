"""Template test: is WDJ0600-2930's XP spectrum closer to the median DA or the median non-DA (DC, DQ) spectrum? Controls are scored leave-one-out."""
import numpy as np,pandas as pd,os
wl=np.arange(380,921,4.);c=pd.read_csv('ctl.csv',dtype={'GaiaEDR3':str});c=c[[os.path.exists(f'ctl/{s}.npy') for s in c.GaiaEDR3]].reset_index(drop=True)
R=[np.load(f'ctl/{s}.npy') for s in c.GaiaEDR3];A0=np.load('raw/A_MEAN_SPECTRUM_XP.npy');G=c.Gmag.astype(float).values;cl=c.specClass.values
rng=np.random.default_rng(1)
def run(lo,hi,deg,gmin,noisy=True):
    k=(wl>lo)&(wl<hi);P=np.vander((wl-640)/200,deg+1)
    def nor(a):
        y=np.log(np.maximum(a[0],1e-20)*wl**2);e=np.maximum(a[1]/np.maximum(a[0],1e-20),.003);b=np.linalg.lstsq(P[k]/e[k,None],y[k]/e[k],rcond=None)[0];return y-P@b,e
    Z=[nor(a) for a in R];Y=np.array([z[0] for z in Z]);eA=nor(A0)[1]
    def st(y,skip=None):   # every star is scored with the target's error weights
        m=np.ones(len(c),bool)
        if skip is not None:m[skip]=False
        T={t:np.median(Y[m&(cl==t)],0) for t in('DA','DC','DQ')};X={t:(((y-v)/eA)[k]**2).sum() for t,v in T.items()};return X['DC']-X['DA'],min(X['DC'],X['DQ'])-X['DA']
    s=np.array([st(z[0],i) for i,z in enumerate(Z)]);a=st(nor(A0)[0]);f=G>gmin;o=[]
    for q in(0,1):
        g=lambda t:(np.median(s[(cl==t)&f,q]),max(1.48*np.median(abs(s[(cl==t)&f,q]-np.median(s[(cl==t)&f,q]))),1))
        def kde(t):
            v=s[(cl==t)&f,q];h=1.06*min(v.std(),g(t)[1])*len(v)**-.2;return np.mean(np.exp(-.5*((a[q]-v)/h)**2)/h)
        o.append('stat%d target %.1f DA %.1f(%.1f) DC %.1f(%.1f) DQ %.1f(%.1f) | density ratio DA/DC %.2f DA/DQ %.2f | DA below target %d/%d, DC above %d/%d'%(q,a[q],*g('DA'),*g('DC'),*g('DQ'),kde('DA')/kde('DC'),kde('DA')/kde('DQ'),(s[(cl=='DA')&f,q]<a[q]).sum(),((cl=='DA')&f).sum(),(s[(cl=='DC')&f,q]>a[q]).sum(),((cl=='DC')&f).sum()))
    return o
for a in((430,860,2,17.9),(430,860,2,18.2),(400,900,2,17.9),(430,860,4,17.9),(600,720,1,17.9),(430,720,2,17.9),(470,700,3,17.9)):
    print(a);[print('   ',x) for x in run(*a)]
