"""Raw Gaia DR4 epochs + OGLE-IV EWS photometry of OGLE-2016-BLG-0357 -> transit tables with observer positions.
Heliocentric frame. pe,pn = parallax displacement of the source (AU, East/North) per unit parallax."""
import pandas as pd,numpy as np,sys
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import astropy.units as U
RA,DE=np.radians([264.674389,-35.506719])
def arr(s,typ=float):
    if not isinstance(s,str): return np.array([])
    return np.array([np.nan if x.strip() in('NaN','null','') else (x.strip().lower()=='true' if x.strip().lower() in('true','false') else typ(x)) for x in s.strip('()"[]').split(',')])
def obs(jd,l2=0.):
    t=Time(jd,format='jd',scale='tcb'); p=get_body_barycentric('earth',t).xyz.to_value(U.AU); s=get_body_barycentric('sun',t).xyz.to_value(U.AU)
    X,Y,Z=p+l2*(p-s)
    return X*np.sin(RA)-Y*np.cos(RA), X*np.cos(RA)*np.sin(DE)+Y*np.sin(RA)*np.sin(DE)-Z*np.cos(DE)
def main():
    a=pd.read_csv('dl_ast'); rows=[]
    for r in a.itertuples():
        t=arr(r.obs_time_tcb)/86400e9; psi=np.radians(arr(r.scan_pos_angle)); y=arr(r.centroid_pos_al); e=arr(r.centroid_pos_error_al); u=arr(r.used_by_agis_al).astype(bool)
        bc=float(r.obs_time_bary_corr)/86400e9; ok=u&np.isfinite(y)&np.isfinite(e)&(e>0)
        if ok.sum()<3: print('dropped transit',r.transit_id,ok.sum()); continue
        w=1/e[ok]**2; m=np.sum(w*y[ok])/w.sum(); chi=np.sum(w*(y[ok]-m)**2)/(ok.sum()-1)
        rows.append((np.mean(t[ok])+bc,np.arctan2(np.sin(psi[ok]).mean(),np.cos(psi[ok]).mean()),r.parallax_factor_al,m,w.sum()**-.5,chi,ok.sum(),r.g_mag,r.agis_source_excess_noise))
    A=pd.DataFrame(rows,columns='t psi plx w e chi n g esn'.split()); A['jd']=A.t+2455197.5; return A
if __name__=='__main__':
    A=main(); A['pe'],A['pn']=obs(A.jd.values,.01)
    print(len(A),'plx factor rms',np.std(A.pe*np.sin(A.psi)+A.pn*np.cos(A.psi)-A.plx),'esn',A.esn.iloc[0],'med e',A.e.median(),'med ccd chi',A.chi.median())
    T=(A.jd-2457936.875)/365.25; M=np.c_[np.sin(A.psi),np.cos(A.psi),A.plx,T*np.sin(A.psi),T*np.cos(A.psi)]
    for s in (0,A.esn.iloc[0]):
        W=1/np.hypot(A.e,s); c,*_=np.linalg.lstsq(M*W.values[:,None],A.w*W,rcond=None); r=A.w-M@c; print('noise',s,'5p',c.round(3),'chi2',((r*W)**2).sum(),len(A)-5)
    A.to_csv('astro.csv',index=False)
    g=pd.read_csv('dl_phot').dropna(subset=['g_flux']).sort_values('g_obs_time'); jd=g.g_obs_time.values+2455197.5; pe,pn=obs(jd,.01)
    G=pd.DataFrame(dict(jd=jd,f=g.g_flux.values,e=g.g_flux_error.values,bp=g.bp_flux.values,ebp=g.bp_flux_error.values,rp=g.rp_flux.values,erp=g.rp_flux_error.values,pe=pe,pn=pn)); G.to_csv('phot.csv',index=False); print('G',len(G))
    O=pd.read_csv('ogle.dat',sep=r'\s+',names='hjd mag err seeing sky'.split()); O['jd']=O.hjd+69.184/86400; O['pe'],O['pn']=obs(O.jd.values)
    f=10**(-.4*(O.mag-14.7)); O['f']=f; O['ef']=f*O.err*.4*np.log(10); O.to_csv('ogle.csv',index=False); print('OGLE',len(O),O.err.describe().round(4).to_dict(), O.seeing.describe().round(2).to_dict())
    y=((O.jd-2451545)/365.25+2000).astype(int); q=abs(O.jd-2457490)>400; print(O[q].groupby(y[q]).mag.agg(['count','mean','median','std']).round(4))
