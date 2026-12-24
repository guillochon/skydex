"""Joint ephemeris from Gaia G + TESS sector phases; 2P test in TESS; Gaia comparison"""
import numpy as np,pandas as pd,glob
from scipy.optimize import least_squares
P0,T0=0.242309971,57500.186179
g=pd.read_csv('findings/code/psr-j1213-4415-spider-counterpart/gaia_ep.csv').dropna(subset=['g_mag'])
print(open('findings/code/psr-j1213-4415-spider-counterpart/analyze.py').read().count('2455197.5'))
t=g.g_obs_time.to_numpy()+55197.0  # Gaia DR4 g_obs_time = BJD_TCB-2455197.5
m0=np.median(g.g_flux);f=g.g_flux.values/m0;e=np.hypot(g.g_flux_error.values/m0,.03)
S={s[9:-4] if 0 else s.replace('\\','/').split('tess_')[1][:4]:np.load(s) for s in sorted(glob.glob('out/tess_*.npz'))}
def D(t,P,n=2):
    x=2*np.pi*(t-T0)/P;return np.column_stack([np.ones(len(t))]+[h(k*x) for k in range(1,n+1) for h in(np.cos,np.sin)])
A=D(t,P0)/e[:,None];c=np.linalg.lstsq(A,f/e,rcond=None)[0];r=f/e-A@c;C=np.linalg.inv(A.T@A)*max(1,(r**2).sum()/(len(t)-5))
print('Gaia n',len(t),'chi2',(r**2).sum(),'coef',np.round(c,4),np.round(np.sqrt(np.diag(C)),4));print('Gaia phase of 1st harmonic max',np.arctan2(c[2],c[1])/2/np.pi)
ep=[t.mean()];ph=[np.arctan2(c[2],c[1])/2/np.pi];er=[np.sqrt(C[2,2])/np.hypot(c[1],c[2])/2/np.pi]
print('sector: amp1 phase err | amp(2f) phase | amp at f/2, 3f/2 with noise')
W=[]
for s,z in S.items():
    x,y=z['t'],z['lc'];y=y-y.mean()
    # red-noise-aware error: scatter of fitted amplitudes at nearby control frequencies
    def fit(fr):
        a=2*np.pi*fr*(x-T0);q=np.linalg.lstsq(np.column_stack([np.cos(a),np.sin(a),np.ones(len(x))]),y,rcond=None)[0];return q[0]+1j*q[1]
    f0=1/P0;sp=1/(x[-1]-x[0]);ctl=lambda f:np.sqrt(np.mean([abs(fit(f+k*1.7*sp))**2/2 for k in list(range(-14,-2))+list(range(3,15))]))
    a=fit(f0);n=ctl(f0);b=fit(2*f0);nb=ctl(2*f0);h=fit(f0/2);nh=ctl(f0/2);k=fit(1.5*f0);nk=ctl(1.5*f0)
    print(s,'%.3f %.3f+-%.3f | %.3f+-%.3f (rel phase %.2f) | %.3f+-%.3f, %.3f+-%.3f'%(abs(a),np.angle(a)/2/np.pi,n/abs(a)/2/np.pi,abs(b),nb,np.angle(b)/2/np.pi,abs(h),nh,abs(k),nk));ep.append(x.mean());ph.append(np.angle(a)/2/np.pi);er.append(n/abs(a)/2/np.pi);W.append((a/n**2,1/n**2,b/nb**2,1/nb**2,h/nh**2*0+abs(h)**2/nh**2,abs(k)**2/nk**2))
W=np.array(W);A1=W[:,0].sum()/W[:,1].sum();B1=W[:,2].sum()/W[:,3].sum();print('mean amp1',abs(A1),'mean amp2/amp1 %.3f+-%.3f'%(abs(B1)/abs(A1),1/np.sqrt(W[:,3].sum().real)/abs(A1)),'phase2',np.angle(B1)/2/np.pi,'chi2 f/2 (12 dof)',W[:,4].sum().real,'3f/2',W[:,5].sum().real)
ep,ph,er=map(np.array,(ep,ph,er));N=(ep-T0)/P0
for deg in(1,2):
    q,cv=np.polyfit(N,ph,deg,w=1/er,cov='unscaled');res=(ph-np.polyval(q,N))/er;print('deg',deg,'chi2',(res**2).sum(),'dof',len(ep)-deg-1,'coef',q,np.sqrt(np.diag(cv)))
    if deg==1:
        P=P0*(1+q[0]);N0=round((60000-T0)/P0);T=T0+N0*P0+(q[1]+q[0]*N0)*P0;cc=cv;sT=np.sqrt(cv[1,1]+2*N0*cv[0,1]+N0**2*cv[0,0])*P0;print('P=%.9f +- %.9f  Tmax(N=%d)=%.5f +- %.5f'%(P,np.sqrt(cv[0,0])*P0,N0,T,sT))
print(np.column_stack([ep,ph,er]))
