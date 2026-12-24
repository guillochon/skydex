"""Self-absorption fits at two epochs and the equipartition size, speed and energy they need, versus redshift (Chevalier 1998, p=3)."""
import csv,json,numpy as np
from scipy.optimize import curve_fit
from astropy.cosmology import Planck15 as C
import os; HERE_=os.path.dirname(os.path.abspath(__file__))+'/../'
D=HERE_+'../radio-brightening-2026/'
T0=59271.; c=2.99792458e10
def ssa(v,S,v1,p=3.): x=v/v1; return S*x**2.5*(1-np.exp(-x**(-(p+4)/2)))
def peak(P): g=np.logspace(-1,1.7,6000); f=ssa(g,*P); i=f.argmax(); return f[i],g[i]
B=list(csv.DictReader(open(D+'band_flux.csv'))); ep={}
for sb,t in (('SB82309',61087.5),('SB82358',61089.5)):
    b=np.array([(float(r['freq_MHz'])/1e3,float(r['flux_mJy']),float(r['err_mJy'])) for r in B if r['sbid']==sb and r['source']=='target']); ep[sb]=(t,b)
# early 2022: 1.66 GHz (two images, 9 Jan), VLASS 3 GHz (5 Feb, integrated; peak 2.61), 0.89 GHz (5 Apr); 3 GHz error = 10% scale + rms
ep['early2022']=(59628.,np.array([(1.6555,2.758,.318),(1.6555,2.293,.225),(3.0,3.057,.34),(.8875,1.805,.159)]))
out={}; rng=np.random.default_rng(1)
for k,(t,b) in ep.items():
    P,cov=curve_fit(ssa,b[:,0],b[:,1],p0=(5,1.5),sigma=b[:,2],absolute_sigma=True,maxfev=9000); chi=float((((b[:,1]-ssa(b[:,0],*P))/b[:,2])**2).sum())
    pk=np.array([peak(q) for q in rng.multivariate_normal(P,cov,400) if q[1]>.05]); a=np.polyfit(np.log(b[:,0]),np.log(b[:,1]),1,w=b[:,1]/b[:,2])[0]
    out[k]=dict(mjd=t,Sp=peak(P)[0],vp=peak(P)[1],Sp_err=float(pk[:,0].std()),vp_err=float(pk[:,1].std()),chi2=chi,dof=len(b)-2,slope=float(a),highest_freq=float(b[:,0].max()))
def phys(S,v,z,dt_obs,eB=1/3,ee=1/3,f=.5):
    dl=C.luminosity_distance(z).value; al=ee/eB                       # S mJy, v GHz observed peak
    R=8.8e15*al**(-1/19)*(f/.5)**(-1/19)*(S/1e3)**(9/19)*dl**(18/19)*(v/5)**-1/(1+z)**(1+9/19)   # D_L, S_nu transformed to the source frame
    Bf=.58*al**(-4/19)*(f/.5)**(-4/19)*(S/1e3)**(-2/19)*dl**(-4/19)*(v/5)*(1+z)**(1+2/19)
    E=(Bf**2/(8*np.pi))*(4/3*np.pi*f*R**3)*(1+al+1/eB-1-al)
    bg=R/(dt_obs*86400/(1+z)*c); L=S*1e-26*4*np.pi*(dl*3.0857e24)**2/(1+z)
    return dict(R=R,B=Bf,E=E,beta_mean=bg,L=L)
if __name__=='__main__':
    tab=[]
    for z in (.02,.05,.1,.15,.2,.3,.4,.6): tab.append(dict(z=z,**{k:{q:float(x) for q,x in phys(e['Sp'],e['vp'],z,e['mjd']-T0).items()} for k,e in out.items()}))
    json.dump(dict(epochs=out,table=tab),open(HERE_+'out/radio.json','w'),indent=1)
    for k,e in out.items(): print(k,{a:round(x,3) for a,x in e.items()})
    for r in tab: print(r['z'],*[f"{k}: R {r[k]['R']:.2e} v/c {r[k]['beta_mean']:.2f} B {r[k]['B']:.3f} E {r[k]['E']:.1e} L {r[k]['L']:.1e} |" for k in ('early2022','SB82358')],'dlnR/dlnt %.2f'%(np.log(r['SB82358']['R']/r['early2022']['R'])/np.log((61089.5-T0)/(59628-T0))))
