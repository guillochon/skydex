"""Priors, MOSFiT model definitions and the common flux-space likelihood."""
import csv,json,os,sys,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.join(HERE,'..')
from astropy.cosmology import Planck15
from scipy.stats import norm
# ---------- redshift priors ----------
ZG=np.linspace(0.003,1.2,2400); DL=Planck15.luminosity_distance(ZG).value; DVDZ=Planck15.differential_comoving_volume(ZG).value
R_HOST=22.669-2.5*np.log10(1/0.86455524)   # DR10 r, corrected for Milky Way dust
MR=R_HOST-5*np.log10(DL)-25                # host absolute r magnitude, no K correction
def schechter(M,Ms=-21.2,a=-1.2): x=10**(-0.4*(M-Ms)); return x**(a+1)*np.exp(-x)
def photoz():   # two-piece normal in ln z matched to the DR10.1 photo-z median and 68% range
    m,lo,hi=0.37920684,0.21316795,0.58454937; l=np.log(ZG); s=np.where(l<np.log(m),np.log(m/lo),np.log(hi/m)); return np.exp(-.5*((l-np.log(m))/s)**2)/ZG
def zpdf(kind):
    vol=DVDZ/(1+ZG)
    p={'host':vol*schechter(MR)*10**(-0.4*(MR+21.2)),   # event rate per galaxy proportional to luminosity
       'hostN':vol*schechter(MR),                       # event rate per galaxy constant
       'photoz':photoz(),'flat':np.ones_like(ZG)}[kind]
    c=np.concatenate(([0],np.cumsum((p[1:]+p[:-1])/2*np.diff(ZG)))); return p/c[-1],c/c[-1]
# ---------- models: name -> (MOSFiT model, free {name:(kind,lo,hi)}, fixed) ----------
L,U='log','lin'
T0=(U,59215.,59279.); AV=('avexp',0.5,3.0); COMMON=dict(t0=T0,av=AV)
TF=(L,2500.,10000.)
MODELS={
 'ni':('ic_ns',dict(mejecta=(L,.1,30),vejecta=(L,3000,40000),fnickel=(L,1e-3,.7),kappa=(U,.05,.2),kappagamma=(L,.027,10),temperature=TF),{}),
 'magnetar':('magnetar',dict(mejecta=(L,.1,30),vejecta=(L,3000,40000),Pspin=(L,1,100),Bfield=(L,.1,100),kappa=(U,.05,.2),kappagamma=(L,.01,10),temperature=TF),dict(Mns=1.4,thetaPB=1.5707963)),
 'csm_shell':('csm',dict(mejecta=(L,.1,30),vejecta=(L,3000,40000),mcsm=(L,.01,30),rho=(L,1e-17,1e-8),r0=(L,.1,300),n=(U,7,12),kappa=(U,.1,.34),temperature=TF),dict(s=0.,delta=0.)),
 'csm_wind':('csm',dict(mejecta=(L,.1,30),vejecta=(L,3000,40000),mcsm=(L,.01,30),rho=(L,1e-17,1e-8),r0=(L,.1,300),n=(U,7,12),kappa=(U,.1,.34),temperature=TF),dict(s=2.,delta=0.)),
 'tde':('tde',dict(bhmass=(L,1e5,1e8),starmass=('kroupa',.08,10),b=(U,0,2),efficiency=(L,1e-3,.4),Tviscous=(L,1e-3,100),lphoto=(U,0,4),Rph0=(L,1e-4,1e4)),{}),
}
MODELS['ni_cut']=('ic_cut',dict(MODELS['ni'][1],cutoff_wavelength=(U,2500,6000)),{})
MODELS['magnetar_cut']=('magnetar_cut',dict(MODELS['magnetar'][1],cutoff_wavelength=(U,2500,6000)),MODELS['magnetar'][2])
_m=np.logspace(np.log10(.08),1,2000); _p=np.where(_m<.5,_m**-1.3,.5*_m**-2.3); _c=np.concatenate(([0],np.cumsum((_p[1:]+_p[:-1])/2*np.diff(_m)))); _c/=_c[-1]
BASE={'ac':2.,'ao':3.}   # uJy, prior width of the ATLAS zero-level offset
def data(path=None,t=(59230.,59400.)):
    d=[(float(r['mjd']),r['band'],float(r['flux']),float(r['err'])) for r in csv.DictReader(open(path or os.path.join(ROOT,'data','phot.csv')))]
    return sorted(x for x in d if t[0]<x[0]<t[1])
class Fit:
    """x (unit cube) -> physical parameters -> MOSFiT model fluxes -> ln likelihood."""
    def __init__(s,model,zprior='host',path=None,bands=None,avscale=None,override=None,tag='',d=None,nint=None,cap=None):
        import mosmodel
        s.cap=cap or {}   # hard upper limits on derived quantities (M_Ni in Msun, EK in 1e51 erg)
        s.d=[p for p in (d or data(path)) if bands is None or p[1] in bands]; s.t=np.array([p[0] for p in s.d]); s.b=[p[1] for p in s.d]; s.bi=np.array(s.b)
        s.f=np.array([p[2] for p in s.d]); s.e=np.array([p[3] for p in s.d])
        s.mos,free,fixed=MODELS[model]; s.fixed=fixed; s.free=dict(COMMON,**free); s.free.update(override or {})
        if avscale: s.free['av']=('avexp',avscale,3.0)
        s.names=['z']+list(s.free)+['lnsys']; s.ndim=len(s.names); s.zp,s.zc=zpdf(zprior)
        par={}
        for k,v in free.items(): par[k]=dict(min_value=v[1],max_value=v[2],log=v[0]==L)
        for k,v in fixed.items(): par[k]=dict(value=v)
        par['texplosion']=dict(min_value=-400.,max_value=400.); par['nhhost']=dict(min_value=0.,max_value=1e23)
        s.M=mosmodel.load(s.mos,[(p[0],p[1]) for p in s.d],par,(tag or model)+str(os.getpid()))
        for n_,k_ in (('diffusion',200),('diffusion_csm',400)):
            if n_ in s.M._modules: s.M._modules[n_].N_INT_TIMES=nint or k_
        s.val={}
        if s.mos=='csm': s._exact_shutoff()
        for k in list(free)+['texplosion','nhhost','lumdist','redshift']:
            if k in s.M._modules: s.M._modules[k].process=(lambda k: lambda **q: {k:s.val[k]})(k)
    def _exact_shutoff(s):
        """MOSFiT's CSM power stops at the end of the forward/reverse shock, but only on a coarse time grid (100 log steps),
        which rounds the stop by up to days. Add grid points on both sides of each stop so it is resolved exactly."""
        dt=next(x for x in s.M._modules.values() if type(x).__name__=='DenseTimes'); c=next(x for x in s.M._modules.values() if type(x).__name__=='CSM'); op=dt.process
        def process(**kw):
            o=op(**kw); q=dict(s.fixed,**s.val); T0_=kw[dt.key('resttexplosion')]
            c.process(**{c.key(k):q[k] for k in ('s','delta','n','kappa','r0','mejecta','mcsm','rho','vejecta')},**{c.key('efficiency'):.5,c.key('resttexplosion'):0.,'dense_times':[0.],c.key('dense_times'):[0.]})
            x=[(t+1.)/86400*(1+e)+T0_ for t in (c._t_FS,c._t_RS) for e in (-1e-7,1e-7) if np.isfinite(t)]
            g=o['dense_times']; o['dense_times']=np.unique(np.concatenate((g,[v for v in x if v<g[-1]]))); o['dense_indices']=np.searchsorted(o['dense_times'],kw['rest_times']); return o
        dt.process=process
    def prior(s,u):
        p=np.empty(s.ndim)
        for i,n in enumerate(s.names):
            if n=='z': p[i]=np.interp(u[i],s.zc,ZG); continue
            if n=='lnsys': p[i]=np.log(.01)+u[i]*np.log(.5/.01); continue
            k,a,b=s.free[n]
            p[i]={U:lambda:a+u[i]*(b-a),L:lambda:a*(b/a)**u[i],'avexp':lambda:-a*np.log1p(-u[i]*(1-np.exp(-b/a))),'kroupa':lambda:np.interp(u[i],_c,_m)}[k]()
        return p
    def flux(s,p,full=False):
        q=dict(zip(s.names,p)); z=q['z']
        for k in s.free:
            if k not in('t0','av'): s.val[k]=q[k]
        s.val.update(redshift=z,lumdist=float(np.interp(z,ZG,DL)),texplosion=q['t0']-s.t[0],nhhost=q['av']*1.8e21)
        with np.errstate(all='ignore'): o=s.M.run_stack(np.full(len(s.M._free_parameters),.5),root='objective')
        m=np.asarray(o['model_observations'],float); f=np.where(np.isfinite(m),10**(-0.4*(np.where(np.isfinite(m),m,99)-23.9)),0.)
        return (f,o) if full else (f,o.get('score_modifier',0.))
    def bad(s,p):
        q=dict(zip(s.names,p))
        if 'MNi' in s.cap and q['mejecta']*q['fnickel']>s.cap['MNi']: return True
        if 'EK' in s.cap and .3*q['mejecta']*1.98841e33*(q['vejecta']*1e5)**2/1e51>s.cap['EK']: return True
        if s.mos=='csm':   # optically thick CSM: r0 < photosphere < outer edge
            AU,MS=1.495978707e13,1.98841e33; k,r0=q['kappa'],q['r0']*AU; ss=s.fixed['s']; Q=q['rho']*r0**ss
            Rc=((3-ss)/(4*np.pi*Q)*q['mcsm']*MS+r0**(3-ss))**(1/(3-ss)); y=Rc**(1-ss)-2*(1-ss)/(3*k*Q)
            if y<=0: return True
            Rp=y**(1/(1-ss)); return not (r0<Rp<Rc)
        return False
    def gauss(s,r,v):
        """ln N(r|0, diag(v) + baseline offsets): each ATLAS band has a free zero level, Gaussian prior, marginalised analytically."""
        L_=-.5*np.sum(r*r/v+np.log(2*np.pi*v))
        for b,sg in BASE.items():
            k=s.bi==b
            if k.any():
                A=np.sum(1/v[k]); B=np.sum(r[k]/v[k]); L_+=.5*B*B/(A+sg**-2)-.5*np.log(1+sg**2*A)
        return L_
    def like(s,p):
        if s.bad(p): return -1e300
        try: f,mod=s.flux(p)
        except Exception: return -1e300
        if not np.isfinite(f).all(): return -1e300
        v=s.e**2+(np.exp(p[-1])*f)**2
        L_=s.gauss(s.f-f,v)+(mod or 0.)
        return L_ if np.isfinite(L_) else -1e300
    def chi2(s,p,sys=.05):
        """chi2 with a 5% model floor, ATLAS zero levels at their best values (penalty included)."""
        f,_=s.flux(p); v=s.e**2+(sys*f)**2; r=s.f-f; c=np.sum(r*r/v)
        for b,sg in BASE.items():
            k=s.bi==b
            if k.any(): c-=np.sum(r[k]/v[k])**2/(np.sum(1/v[k])+sg**-2)
        return float(c)
