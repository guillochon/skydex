"""Weight the nested-sampling draws with a Galactic model (density, kinematics, event rate, remnant mass functions).
Priors: disc h_R 2.6 kpc h_z 0.30 kpc; thick 3.6/0.90, 12%; halo r^-2.8, 0.5% locally; R0 8.2, z0 0.02, V0 233; Sun (11.1,12.2,7.3).
Dispersions (R,phi,z): thin 38/26/20, thick 65/50/40, halo 140/110/100 km/s; drift 12/50/200. Remnants add an isotropic Gaussian kick per axis."""
import os; os.chdir(os.path.dirname(os.path.abspath(__file__)))   # data files sit next to the scripts
import os,sys,glob,pickle,json
import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
K=4.74047; KAP=8.144; l,b=np.radians([47.54345920813073,8.826060756447362]); R0,Z0,V0=8.2,.02,233.; US=np.array([11.1,12.2,7.3])
rng=np.random.default_rng(5)
from astropy.coordinates import SkyCoord
import astropy.units as u
c0=SkyCoord(ra=281.488209538*u.deg,dec=16.966808683*u.deg)
def pm2gal():
    g=SkyCoord(ra=np.repeat(c0.ra.deg,2)*u.deg,dec=np.repeat(c0.dec.deg,2)*u.deg,pm_ra_cosdec=np.array([1.,0.])*u.mas/u.yr,pm_dec=np.array([0.,1.])*u.mas/u.yr).galactic
    return np.array([g.pm_l_cosb.value,g.pm_b.value])   # columns: E, N
G=pm2gal()
el=np.array([-np.sin(l),np.cos(l),0]); eb=np.array([-np.sin(b)*np.cos(l),-np.sin(b)*np.sin(l),np.cos(b)])
def dens(D):
    x=R0-D*np.cos(b)*np.cos(l); y=D*np.cos(b)*np.sin(l); R=np.hypot(x,y); Z=np.abs(D*np.sin(b)+Z0)
    return np.array([np.exp(-(R-R0)/2.6-Z/.30),.12*np.exp(-(R-R0)/3.6-Z/.90),.005*(np.sqrt(R*R+Z*Z/.36)/R0)**-2.8]),R,np.arctan2(y,x)
S=[(38,26,20,12),(65,50,40,50),(140,110,100,200)]
def pvel(D,mE,mN,comp,kick=0.):
    """density of (mu_E,mu_N) [mas/yr]^-2 for a population component at distance D"""
    ml=G[0,0]*mE+G[0,1]*mN; mb=G[1,0]*mE+G[1,1]*mN
    _,R,ph=dens(D); sR,sp,sz,dr=S[comp]
    er=np.array([-np.cos(ph),np.sin(ph),0*ph]); ep=np.array([np.sin(ph),np.cos(ph),0*ph])  # in (U toward GC, V, W): outward radial & rotation
    er=np.array([-np.cos(ph),np.sin(ph),0*ph]); 
    mean=ep*(V0-dr)-(US+np.array([0,V0,0]))[:,None]
    a=np.array([el@mean,eb@mean]); 
    def cov(p,q): 
        s=[sR,sp,sz]; e=[er,ep,np.array([0*ph,0*ph,1+0*ph])]
        return sum((si**2+kick**2)*np.einsum('i,ij->j',p,ei)*np.einsum('i,ij->j',q,ei) for si,ei in zip(s,e))
    f=(K*D)**2; sll,sbb,slb=cov(el,el)/f,cov(eb,eb)/f,cov(el,eb)/f
    x,y=ml-a[0]/(K*D),mb-a[1]/(K*D); det=sll*sbb-slb**2
    return np.exp(-.5*(sbb*x*x+sll*y*y-2*slb*x*y)/det)/(2*np.pi*np.sqrt(det))
# source absolute magnitude prior from nearby Gaia stars of the same dereddened colour
import pandas as pd
h=pd.read_csv('lf_hist.csv').n.values; ed=np.arange(-2,9.01,.5); LF=(h+.3)/h.sum()   # Gaia DR3, 6.5 < parallax < 100 mas, 1.08 < BP-RP < 1.24
G0,AG=18.515,1.0
def psrc(D,mode):
    if mode=='flat': return np.ones_like(D)
    M=G0-AG-5*np.log10(D*100); i=np.clip(((M+2)/.5).astype(int),0,len(LF)-1); r=LF[i]*((M>-2)&(M<9))
    if mode=='dwarf': r=r*(M>5)
    if mode=='evolved': r=r*(M<5)
    return r
def lnmf(M,cls,var=''):
    """number per ln M, normalised to relative space density (all stars = 1)"""
    g=lambda m,s:np.exp(-.5*((M-m)/s)**2)/s/2.5066*M
    if cls=='WD': return .10*(.85*g(.62,.10)+.15*g(.9,.17))*(M<1.38)
    if cls=='NS': return .008*(.75*g(1.35,.12)+.25*g(1.8,.25))*(M>1.1)*(M<2.3)
    if cls=='BH':
        if var=='logflat': return .0015*np.ones_like(M)/np.log(30/2.3)*(M>2.3)
        return .0015*(.9*g(8.,3.)*(M>2.3)+.1/np.log(5/2.3)*(M>2.3)*(M<5))
def weights(o,CC,cls,src='cmd',kick=None,var='',K2=12):
    X=o['X'];C=o['L']; n=len(X); L5=np.linalg.cholesky(CC); d=np.repeat(C,K2,0)+rng.normal(size=(n*K2,5))@L5.T
    X=np.repeat(X,K2,0); pi=np.exp(X[:,3]); M=np.exp(X[:,5]); th=KAP*M*pi; tE=np.exp(X[:,2]); mu=th/tE*365.25
    pS=d[:,2]+.04; ok=(pS>.03)&(pS<5); pS=np.where(ok,pS,1.); DS=1/pS; pL=pS+th*pi; DL=1/pL
    mSE,mSN=d[:,3],d[:,4]; mLE,mLN=mSE+mu*np.sin(X[:,4]),mSN+mu*np.cos(X[:,4])
    r,_,_=dens(DS); s=sum(r[i]*pvel(DS,mSE,mSN,i) for i in range(3))*DS**4*psrc(DS,src)      # p(pi_S)=rho D^2 * D^2
    r,_,_=dens(DL); kick={'WD':0,'NS':200,'BH':80}[cls] if kick is None else kick
    q=sum(r[i]*pvel(DL,mLE,mLN,i,kick) for i in range(3))*DL**4
    w=ok*s*q*(th*pi)*mu**2*th*mu*lnmf(M,cls,var)     # Jacobian pi_rel, mu^2; rate theta_E*mu
    return w,dict(M=M,DL=DL,DS=DS,th=th,piE=pi,tE=tE,muE=mu*np.sin(X[:,4]),muN=mu*np.cos(X[:,4]),u0=o['sgn']*X[:,1],g=X[:,6],phi=X[:,4],t0=X[:,0],vL=K*DL*np.hypot(mLE,mLN),mLE=mLE,mLN=mLN,dE=np.exp(X[:,7])*np.sin(X[:,8]) if o['nb'] else 0*M,dN=np.exp(X[:,7])*np.cos(X[:,8]) if o['nb'] else 0*M)
def wq(x,w,q=(16,50,84)):
    i=np.argsort(x); c=np.cumsum(w[i]); return np.interp(np.array(q)/100*c[-1],c,x[i])
CLS={0.3:'WD',1.1:'NS',2.3:'BH'}
def table(seed,src='cmd',var='',kick=None,verbose=False):
    out={}
    for f in glob.glob('nest/*.pkl'):
        o,CC=pickle.load(open(f,'rb'))
        if o['seed']!=seed: continue
        cls=CLS[o['win'][0]]; w,q=weights(o,CC,cls,src,kick.get(cls) if kick else None,var)
        lw=np.log(o['win'][1]/o['win'][0]); lnz=o['lnZ']+np.log(lw)+np.log(max(w.mean(),1e-300)); neff=w.sum()**2/(w**2).sum()
        out[o['name'],cls]=(lnz,w,q,neff)
    return out
if __name__=='__main__':
    print('LF',dict(zip(ed[:-1],h)))
    from quiet import quiet; quiet()
    for seed in (int(sys.argv[1]),):
        for lab,kw in (('base',{}),('BH log-flat',dict(var='logflat')),('no kick',dict(kick=dict(NS=0,BH=0,WD=0))),('big BH kick',dict(kick=dict(BH=200,NS=200,WD=0))),('src flat',dict(src='flat')),('src dwarf',dict(src='dwarf')),('src evolved',dict(src='evolved'))):
            t=table(seed,**kw); z0=t['minus','BH'][0]; w,q=t['minus','BH'][1:3]
            print(seed,f'{lab:12s}','M',wq(q['M'],w).round(2),'DL',wq(q['DL'],w).round(2),'DS',wq(q['DS'],w).round(2),'vL',wq(q['vL'],w).round(0),'neff',int(t['minus','BH'][3]),'| ln odds vs minus/BH',{k[0]+'/'+k[1]:round(float(v[0]-z0),1) for k,v in t.items() if k!=('minus','BH')},flush=True)
