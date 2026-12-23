"""Joint timing. Every band: own mean and own cos/sin amplitudes of harmonic 1 only through a shared phase; noise rescaled to unit chi2 per band."""
import numpy as np,pandas as pd
T0=2459000.5;D=86400.
def load(extra=()):
    d=pd.read_csv('epochs.csv');B={}
    for k,g in d.groupby('band'):
        f=10**(-.4*g.dmag.values);e=.921*f*np.hypot(g.err.values,.01);B[k]=[g.bjd_tdb.values-T0,f,e,np.zeros(len(g),int)]
    a=pd.read_csv('atlas.csv')
    for k,g in a.groupby('filter'): B['ATLAS '+k]=[g.bjd_tdb.values-T0,g.flux_uJy.values/40.,np.hypot(g.err_uJy.values,5)/40.,pd.factorize(g.block)[0]]
    for k,v in extra: B[k]=v
    for k,(t,y,e,b) in B.items():
        y=y.astype(float).copy()
        for j in np.unique(b): m=b==j;y[m]-=np.average(y[m],weights=e[m]**-2.)
        B[k]=(t,y,e,b)
    return B
def chi(B,ph,nh=1,shared=False):
    """ph: dict band->phase (cycles). returns total scaled chi2 with free amplitude, independent phase per band if not shared"""
    pass
