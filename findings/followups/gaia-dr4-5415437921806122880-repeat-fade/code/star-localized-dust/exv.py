"""Extinction curve of the 2016 fade from Gaia DR4 BP/RP epoch photometry and epoch spectra"""
import pandas as pd,numpy as np
d=pd.read_csv("dl/EPOCH_PHOTOMETRY.bin");yr=2010+d.g_obs_time/365.25
q=(yr>2018.3)&(d.bp_mag-d.rp_mag).between(1.02,1.16)
b0={k:np.median(d[k+"_mag"][q]) for k in("g","bp","rp")};print(b0,q.sum(),{k:1.4826*np.median(abs(d[k+"_mag"][q]-b0[k])) for k in b0})
s={k:1.4826*np.median(abs(d[k+"_mag"][q]-b0[k])) for k in b0}
for a,c in((2016.18,2016.19),(2016.32,2016.34),(2016.4,2016.42),(2016.48,2016.7),(2016.7,2017.06),(2017.1,2017.6),(2017.6,2018.1),(2014.5,2014.9),(2015.0,2015.9)):
    m=(yr>a)&(yr<c)&(d.bp_mag-d.rp_mag).between(1.0,1.45)
    D={k:np.median(d[k+"_mag"][m])-b0[k] for k in b0};e={k:s[k]*np.hypot(1/np.sqrt(m.sum()),1/np.sqrt(q.sum())) for k in b0};r=D["bp"]/D["rp"]
    print(a,m.sum(),{k:(round(D[k],3),round(e[k],3)) for k in D},"BP/RP ratio",round(r,2),"+-",round(abs(r)*np.hypot(e["bp"]/D["bp"],e["rp"]/D["rp"]),2))
