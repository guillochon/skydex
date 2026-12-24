"""XRT: which catalogued star do the photons follow? Poisson likelihood with the XRT PSF (King, rc 5.8 arcsec, beta 1.55)"""
import numpy as np,pandas as pd,io,contextlib,warnings;warnings.filterwarnings('ignore')
src=open('swift_xrt.py').read().split("E=lambda")[0]
with contextlib.redirect_stdout(io.StringIO()):exec(src)
from scipy.optimize import minimize
F=pd.read_csv('gaia/field.csv');F['x']=(F.ra-ra)*np.cos(np.radians(de))*3600;F['y']=(F.dec-de)*3600;F['s']=np.hypot(F.x,F.y);N=F[F.s<32].sort_values('s');print(N[['s','x','y','phot_g_mean_mag','pmra','pmdec']].round(1).to_string())
Rm=60;m=r<Rm;ex,ey=dx[m],dy[m];b=((r>60)&(r<200)).sum()/(np.pi*(200**2-60**2));rc,be=5.8,1.55
psf=lambda x,y:(be-1)/np.pi/rc**2*(1+((ex-x)**2+(ey-y)**2)/rc**2)**-be
def fit(ps):
    S=np.array([psf(*p) for p in ps]) if ps else np.zeros((0,m.sum()))
    if not ps:return np.log(np.full(m.sum(),b)).sum(),[]
    f=lambda a:-(np.log(b+np.maximum(a,0)@S).sum()-np.maximum(a,0).sum());o=min((minimize(f,np.full(len(ps),q),bounds=[(0,40)]*len(ps)) for q in(.5,3,8)),key=lambda z:z.fun);return -o.fun,o.x.round(1)
L0=fit([])[0];P={q.source_id:(q.x,q.y) for q in N.itertuples()};T=(0,0);print('events <60"',m.sum(),'bkg',b*np.pi*Rm**2)
for s,p in P.items():print('one source at',s,'TS %.1f counts %s'%(2*(fit([p])[0]-L0),fit([p])[1]))
g=[(2*(fit([(x,y)])[0]-L0),x,y) for x in range(-40,41,2) for y in range(-40,41,2)];print('best free position',max(g))
a=fit([T]);
g=[(2*(fit([T,(x,y)])[0]-a[0]),x,y,*fit([T,(x,y)])[1]) for x in range(-50,51,4) for y in range(-50,51,4)];print('best second source with target kept',max(g))
z=max(g);print('target TS with second source kept: %.1f'%(2*(fit([T,z[1:3]])[0]-fit([z[1:3]])[0])))
for s,p in P.items():
    if s!=6144679731792483072:c=fit([T,p]);print('pair target+',s,'extra TS %.1f counts %s; target TS given it %.1f'%(2*(c[0]-a[0]),c[1],2*(c[0]-fit([p])[0])))
# local detection significance over trial positions (blank sky)
rng=np.random.default_rng(5);t0=2*(a[0]-L0);cnt=0;n=0
al=np.column_stack([dx,dy])
for _ in range(1500):
    q=rng.uniform(-400,400,2)
    if np.hypot(*q)<90:continue
    X=al-q;k=np.hypot(*X.T)<Rm;ex,ey=X[k].T;m=k;l0=np.log(np.full(k.sum(),b)).sum();S=psf(0,0);v=max((np.log(b+aa*S).sum()-aa-l0) for aa in(0,1,2,3,4,6,8,12));cnt+=2*v>=t0;n+=1
print('target TS %.1f; random sky positions with TS at least that: %d of %d'%(t0,cnt,n))
