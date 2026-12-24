"""Heated Roche-lobe companion light-curve model. usage: lcm.py seed nstep"""
import numpy as np,pandas as pd,sys,json,os,glob
from astropy.io import fits
G,Ms,Rs,sb,c0,pc=6.674e-8,1.989e33,6.957e10,5.6704e-5,2.998e18,3.0857e18;P,T0=0.242309521,60000.09856;PS=P*86400;EBV=.0975
B={'G':('GAIA3.G',2.5),'BP':('GAIA3.Gbp',3.2),'g':('DECam.g',3.64),'r':('DECam.r',2.39),'i':('DECam.i',1.69),'U':('UVOT.U',4.97),'W1':('UVOT.UVW1',6.2),'M2':('UVOT.UVM2',8.6),'W2':('UVOT.UVW2',7.6)}
# approximate A/E(B-V): Schlafly & Finkbeiner 2011 optical (0.86 already in the map scale for g,r,i), Fitzpatrick 1999 for the UV
AB={'G':0.0,'BP':0.0};VEGA={'G':3.228e-20 if 0 else None}
TG=np.array(sorted(int(f[-10:-5].strip('_').split('_')[-1]) for f in glob.glob('ck/m05_*.fits')));LB={}
GF={}
for T in TG:d=fits.open(f'ck/m05_{T}.fits')[1].data;GF[T]=(np.array(d['WAVELENGTH'],float),np.array(d['g45'],float))
def syn(b):
    w,t=np.loadtxt(f'ck/{B[b][0]}.dat').T;o=[]
    for T in TG:lam,f=GF[T];y=np.interp(w,lam,f);o.append(np.trapezoid(y*t*w,w)/np.trapezoid(t*c0/w,w))   # photon-weighted f_nu
    return np.array(o)
for b in B:LB[b]=np.log(syn(b))
# Gaia Vega zero points in f_nu: G 3228.75, BP 3552.01 Jy ; others AB (UVOT converted to AB)
ZJ={'G':3228.75,'BP':3552.01}
U1=dict(G=.5,BP=.55,g=.6,r=.5,i=.4,U=.65,W1=.7,M2=.7,W2=.7)
nt,npf=20,36;ct=(np.arange(nt)+.5)/nt*2-1;pf=(np.arange(npf)+.5)/npf*2*np.pi;CT,PF=np.meshgrid(ct,pf,indexing='ij');CT,PF=CT.ravel(),PF.ravel();ST=np.sqrt(1-CT**2);NV=np.column_stack([CT,ST*np.cos(PF),ST*np.sin(PF)]) # x toward pulsar, z spin axis
dO=4*np.pi/len(CT)
def surf(q,f):
    """companion at origin, pulsar at x=1, q=M2/M1; f = nose radius / L1 distance"""
    mu=q/(1+q);om=lambda x,y,z:-mu/np.sqrt(x*x+y*y+z*z)-(1-mu)/np.sqrt((x-1)**2+y*y+z*z)-.5*((x-(1-mu))**2+y*y)
    lo,hi=1e-3,.9
    g=lambda x:mu/x**2-(1-mu)/(1-x)**2+(x-(1-mu))*-1 
    for _ in range(50):
        m=.5*(lo+hi)
        if g(m)>0:lo=m
        else:hi=m
    xl=lo;W=om(f*xl,0,0);a=np.full(len(NV),1e-3);b=np.full(len(NV),f*xl*1.0001)
    for _ in range(32):
        m=.5*(a+b);k=om(*(NV*m[:,None]).T)<W;a=np.where(k,m,a);b=np.where(k,b,m)
    X=NV*a[:,None];r=a;e=X-[1,0,0];d2=(e**2).sum(1);gr=mu*X/r[:,None]**3+(1-mu)*e/d2[:,None]**1.5-np.column_stack([X[:,0]-(1-mu),X[:,1],0*r]);gm=np.sqrt((gr**2).sum(1));n=gr/gm[:,None];area=r**2*dO/(n*NV).sum(1)
    cp=-(n*e).sum(1)/np.sqrt(d2);return n,area,gm,np.clip(cp,0,None)/d2
PH=np.linspace(0,1,33)
def model(p,bands,M1=1.6):
    """p: logM2,cosi,f,Tb,logLirr(erg/s heating),d(kpc)"""
    lm,ci,f,Tb,lL,d=p;M2=10**lm;a=(G*(M1+M2)*Ms*PS**2/4/np.pi**2)**(1/3);n,A,gm,cp=surf(M2/M1,f);gd=(gm/np.average(gm,weights=A))**.32
    T=(Tb**4*gd+10**lL/(4*np.pi*a*a)*cp/sb)**.25;si=np.sqrt(1-ci*ci);x=2*np.pi*PH  # phase 0 = day side facing us: observer direction toward +x (pulsar in front)
    O=np.column_stack([si*np.cos(x),si*np.sin(x),np.full(len(x),ci)]);mu=np.clip(n@O.T,0,None);lt=np.log(np.clip(T,3500,12000));o={}
    for b in bands:
        I=np.exp(np.interp(lt,np.log(TG),LB[b]));u=U1[b];Fl=(I*A)@(mu*(1-u*(1-mu)))/(1-u/3)*a*a/(d*1e3*pc)**2
        o[b]=-2.5*np.log10(Fl/np.pi*np.pi/np.pi*1.0)   # ck04 fluxes are surface fluxes F; I=F/pi
        zp=ZJ[b]*1e-23 if b in ZJ else 3631e-23;o[b]=o[b]+2.5*np.log10(zp)+B[b][1]*EBV
    return o,(T,A*a*a/Rs**2,a,cp)
def data():
    g=pd.read_csv('findings/code/psr-j1213-4415-spider-counterpart/gaia_ep.csv');D=[]
    tc=lambda t:t+55197.0-1.550519768e-8*(t+55197-43144.0003725)
    x=g.dropna(subset=['g_mag']);D.append(('G',tc(x.g_obs_time.to_numpy()),x.g_mag.to_numpy(),np.hypot(1.086*x.g_flux_error/x.g_flux,.04).to_numpy()))
    x=g[g.bp_flux.notna()];ph=((tc(x.bp_obs_time.to_numpy())-T0)/P)*2*np.pi;M=np.column_stack([np.ones(len(x)),np.cos(ph),np.sin(ph)]);k=np.ones(len(x),bool)
    for _ in range(6):q=np.linalg.lstsq(M[k]/x.bp_flux_error.to_numpy()[k,None],(x.bp_flux/x.bp_flux_error).to_numpy()[k],rcond=None)[0];rr=(x.bp_flux.to_numpy()-M@q);sg=1.48*np.median(abs(rr[k]));k=abs(rr)<4*np.maximum(sg,x.bp_flux_error.to_numpy())
    if __name__=='__main__':print('BP epochs kept',k.sum(),'of',len(k))
    x=x[k];D.append(('BP',tc(x.bp_obs_time.to_numpy()),x.bp_flux.to_numpy(),np.hypot(x.bp_flux_error,.05*x.bp_flux).to_numpy()))
    if (os.path.exists('out/decam_psf.csv') and 'nsc' not in sys.argv):
        d=pd.read_csv('out/decam_psf.csv')
        for b in 'gri':
            y=d[d['filter']==b]
            if len(y):D.append((b,y.bmjd.to_numpy(),y.mag.to_numpy(),np.hypot(y.err,.03).to_numpy()))
    else:
        d=pd.read_csv('findings/code/psr-j1213-4415-spider-counterpart/decam_nsc.csv');from astropy.time import Time;from astropy.coordinates import SkyCoord,EarthLocation
        t=Time(d.mjd.to_numpy(),format='mjd',scale='utc',location=EarthLocation.from_geodetic(-70.8,-30.17,2200));d['bmjd']=(t.tdb+t.light_travel_time(SkyCoord(183.49266,-44.25691,unit='deg'))).mjd
        for b in 'gr':
            y=d[(d['filter']==b)];D.append((b,y.bmjd.to_numpy(),y.mag_auto.to_numpy(),np.hypot(y.magerr_auto,.05).to_numpy()))
    uv=json.load(open('out/uvot.json'));zp=dict(uuu=19.36,uw1=18.95,um2=18.54,uw2=19.11)
    for k,b in(('uuu','U'),('uw1','W1'),('um2','M2'),('uw2','W2')):
        y=[r for r in uv if r[0]==k];D.append((b,np.array([r[1] for r in y]),np.array([r[4]/10**(.4*zp[k]) for r in y]),np.array([np.hypot(r[5],.1*max(r[4],0))/10**(.4*zp[k]) for r in y])))
    return D
D=data();LIN={'U','W1','M2','W2'};bands=[d[0] for d in D];PHD=[(d[1]-T0)/P for d in D];BPZ=25.3310
def lnp(v,full=False):
    lm,ci,f,Tb,lL,ld,dp=v[:7];off=dict(zip('gri',v[7:]))
    if not(-1.8<lm<-.1 and 0<=ci<.98 and .3<f<.999 and 3500<Tb<7000 and 32<lL<36 and -.7<ld<1.3 and abs(dp)<.05):return -np.inf
    m,x=model((lm,ci,f,Tb,lL,10**ld),bands);ch=0;C={}
    if x[0].max()>12000:return -np.inf
    for (b,t,y,e),ph in zip(D,PHD):
        z=np.interp((ph-dp)%1,PH,m[b])
        if b=='BP':z=10**(-.4*(z-BPZ))
        elif b in LIN:z=10**(-.4*z)
        else:z=z+off.get(b,0)
        r=(y-z)/e;C[b]=(r@r,len(y));ch+=r@r
    ch+=sum((o/.03)**2 for o in off.values())
    return (-.5*ch+ld*np.log(10)*0) if not full else (ch,C,m,x)
if __name__=='__main__':
    import emcee,time;seed,ns=int(sys.argv[1]),int(sys.argv[2]);rng=np.random.default_rng(seed);nd=7+sum(b in 'gri' for b in bands);t0=time.time()
    from scipy.optimize import differential_evolution
    bd=[(-1.7,-.2),(0,.95),(.4,.99),(3600,6900),(32.5,35.5),(-.5,1.2),(-.04,.04)]+[(-.08,.08)]*(nd-7)
    s=differential_evolution(lambda v:min(-lnp(v),1e6) if np.isfinite(lnp(v)) else 1e6,bd,seed=seed,maxiter=25,popsize=6,polish=False);print('DE',s.fun*2,s.x.round(3),time.time()-t0,flush=True)
    p0=s.x+rng.normal(size=(40,nd))*np.array([.15,.05,.03,80,.1,.05,.003]+[.01]*(nd-7));p0=np.array([p if np.isfinite(lnp(p)) else s.x+rng.normal(size=nd)*1e-3 for p in p0])
    S=emcee.EnsembleSampler(40,nd,lnp,moves=[(emcee.moves.DEMove(),.7),(emcee.moves.StretchMove(),.3)])
    np.random.seed(seed);S.run_mcmc(p0,ns);np.savez(f'out/mc_{seed}{"_nsc" if "nsc" in sys.argv else ""}.npz',c=S.get_chain(),l=S.get_log_prob());print('done',time.time()-t0,'best chi2',-2*S.get_log_prob().max(),'acc',S.acceptance_fraction.mean())
