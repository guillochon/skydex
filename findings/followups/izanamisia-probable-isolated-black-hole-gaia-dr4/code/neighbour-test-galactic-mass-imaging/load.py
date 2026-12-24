"""Transit-average the Gaia DR4 epoch data of 4511290951726598656 and check against the archive 5-parameter fit."""
import pandas as pd,numpy as np,sys
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import astropy.units as U
D=sys.argv[1] if len(sys.argv)>1 else '.'
RA,DE=np.radians([281.488209538151,16.96680868263056])
def arr(s,typ=float):
    if not isinstance(s,str): return np.array([])
    return np.array([np.nan if x.strip() in('NaN','null','') else (x.strip().lower()=='true' if x.strip().lower() in('true','false') else typ(x)) for x in s.strip('()"').split(',')])
def main():
    a=pd.read_csv(D+'/gaia/EPOCH_ASTROMETRY.csv'); rows=[];raw=[]
    for r in a.itertuples():
        t=arr(r.obs_time_tcb)/86400e9; psi=np.radians(arr(r.scan_pos_angle)); y=arr(r.centroid_pos_al); e=arr(r.centroid_pos_error_al); u=arr(r.used_by_agis_al).astype(bool)
        bc=float(r.obs_time_bary_corr)/86400e9
        ok=u&np.isfinite(y)&np.isfinite(e)&(e>0)
        if ok.sum()<3: continue
        w=1/e[ok]**2; m=np.sum(w*y[ok])/w.sum(); chi=np.sum(w*(y[ok]-m)**2)/(ok.sum()-1)
        rows.append((np.mean(t[ok])+bc,np.arctan2(np.sin(psi[ok]).mean(),np.cos(psi[ok]).mean()),r.parallax_factor_al,m,w.sum()**-.5,chi,ok.sum(),r.g_mag))
    A=pd.DataFrame(rows,columns='t psi plx w e chi n g'.split())
    A['jd']=A.t+2455197.5
    return A
def obs(jd):
    """parallax displacement (E,N) per unit parallax for an observer 1.01 AU out along the Earth direction (L2)"""
    p=get_body_barycentric('earth',Time(jd,format='jd',scale='tcb')).xyz.to_value(U.AU); s=get_body_barycentric('sun',Time(jd,format='jd',scale='tcb')).xyz.to_value(U.AU)
    X,Y,Z=p+0.01*(p-s)
    return X*np.sin(RA)-Y*np.cos(RA), X*np.cos(RA)*np.sin(DE)+Y*np.sin(RA)*np.sin(DE)-Z*np.cos(DE)
if __name__=='__main__':
    A=main(); pe,pn=obs(A.jd.values)
    print(len(A),'parallax factor check rms',np.std(pe*np.sin(A.psi)+pn*np.cos(A.psi)-A.plx))
    T=(A.jd-2457936.875)/365.25   # J2017.5
    M=np.c_[np.sin(A.psi),np.cos(A.psi),A.plx,T*np.sin(A.psi),T*np.cos(A.psi)]
    for s in (0,.41):
        W=1/np.hypot(A.e,s); c,*_=np.linalg.lstsq(M*W.values[:,None],A.w*W,rcond=None); r=A.w-M@c; print('ens',s,'5p',c.round(3),'chi2',(r*r*W*W).sum(),'med e',A.e.median())
    A['pe']=pe;A['pn']=pn
    A.to_csv(D+'/astro.csv',index=False)
    g=pd.read_csv(D+'/gaia/EPOCH_PHOTOMETRY.csv').dropna(subset=['g_flux']).sort_values('g_obs_time'); jd=g.g_obs_time.values+2455197.5
    pe,pn=obs(jd); P=pd.DataFrame(dict(jd=jd,f=g.g_flux.values,e=g.g_flux_error.values,bp=g.bp_flux.values,ebp=g.bp_flux_error.values,rp=g.rp_flux.values,erp=g.rp_flux_error.values,pe=pe,pn=pn)); P.to_csv(D+'/phot.csv',index=False); print(len(P))
