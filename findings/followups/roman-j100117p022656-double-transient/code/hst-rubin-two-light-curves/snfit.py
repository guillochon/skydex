import numpy as np,pandas as pd,sncosmo,sys,itertools,warnings;warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
from astropy.cosmology import Planck18 as cosmo
T=pd.read_csv('rubin_AB.csv');D={}
for c in 'AB':
    t=T[T.comp==c];m=list(t.mjd);b=list(t.band);f=list(t.flux);e=list(np.hypot(t.err_adopted,.03*t.flux))
    # Roman gained flux (parent table) and pre-event limits, HST Dec 23 (A minus pre-event host)
    rom={'A':[(61337.45,'f062',0,45),(61356.05,'f062',0,45),(61382.122,'f062',721,45),(61382.128,'f158',428,65)],'B':[(61337.45,'f062',0,45),(61356.05,'f062',0,45),(61382.122,'f062',611,42),(61382.128,'f158',287,60)]}[c]
    hst={'A':(61397.464,'acswf::f606w',176.,35.),'B':(61397.464,'acswf::f606w',800.,35.)}[c]
    for r in rom+[hst]: m.append(r[0]);b.append(r[1]);f.append(r[2]);e.append(r[3])
    o=np.argsort(m);D[c]=[np.array(x)[o] for x in(m,b,f,e)]
EBV=.015
def mk(src):
    if src=='salt3': return sncosmo.Model('salt3-nir',effects=[sncosmo.F99Dust()],effect_names=['mw'],effect_frames=['obs'])
    return sncosmo.Model(src,effects=[sncosmo.F99Dust(),sncosmo.F99Dust()],effect_names=['h','mw'],effect_frames=['rest','obs'])
def shape(M,z,t0,p,d,src):
    if src=='salt3': M.set(z=z,t0=t0,x0=1e-5,x1=p[0],c=p[1],mwebv=EBV)
    else: M.set(z=z,t0=t0,amplitude=1e-12,hebv=p[0],mwebv=EBV)
    return np.nan_to_num(M.bandflux(d[1],d[0],zp=31.4,zpsys='ab'))
def lin(s,d):
    w=d[3]**-2.;a=max((s*d[2]*w).sum()/max((s*s*w).sum(),1e-300),0);return a,(d[2]-a*s)/d[3]
def one(M,src,z,d,t0s):
    pri=(lambda p:[p[0]/1.,(p[1]+.0)/.1]) if src=='salt3' else (lambda p:[p[0]/.3])
    lo,hi=([-4,-.4],[4,.5]) if src=='salt3' else ([0.],[1.5]);best=None
    fun=lambda q:np.r_[lin(shape(M,z,q[0],q[1:],d,src),d)[1],pri(q[1:])]
    for t in t0s:
        r=least_squares(fun,[t]+([0,0] if src=='salt3' else [.1]),bounds=([61340]+lo,[61440]+hi),diff_step=1e-3 if 0 else None,x_scale=[3,.5,.05] if src=='salt3' else [3,.1])
        if best is None or r.cost<best.cost: best=r
    a,res=lin(shape(M,z,best.x[0],best.x[1:],d,src),d);return 2*best.cost,best.x,a,res
def lens(M,src,z,s0,free=False):
    # one supernova seen twice: shared colour and stretch, separate time and scale
    pri=(lambda p:[p[0]/1.,p[1]/.1]) if src=='salt3' else (lambda p:[p[0]/.3]);lo,hi=([-4,-.4],[4,.5]) if src=='salt3' else ([0.],[1.5])
    fun=lambda q:np.r_[lin(shape(M,z,q[0],q[2:],D['A'],src),D['A'])[1],lin(shape(M,z,q[1],q[2:],D['B'],src),D['B'])[1],pri(q[2:])];best=None
    for a,b in s0:
        r=least_squares(fun,[a,b]+([0,0] if src=='salt3' else [.1]),bounds=([61340,61340]+lo,[61440,61440]+hi),x_scale=[3,3,.5,.05] if src=='salt3' else [3,3,.1])
        if best is None or r.cost<best.cost: best=r
    q=best.x;return 2*best.cost,q,lin(shape(M,z,q[0],q[2:],D['A'],src),D['A'])[0]/1,lin(shape(M,z,q[1],q[2:],D['B'],src),D['B'])[0],best
if __name__=='__main__':
    print({c:len(D[c][0]) for c in D})
    M=mk('salt3')
    for z in(.3,.5,.65,.771,.9,1.,1.2,1.4):
        A=one(M,'salt3',z,D['A'],[61375,61381]);B=one(M,'salt3',z,D['B'],[61388,61396]);mb=[]
        for q in(A,B):
            M.set(z=z,t0=q[1][0],x0=1e-5*q[2],x1=q[1][1],c=q[1][2]);mb.append(M.source_peakabsmag('bessellb','ab',cosmo=cosmo) if q[2]>0 else 9)
        L=lens(M,'salt3',z,[(A[1][0],B[1][0])])
        print('z',z,'A chi2 %.1f'%A[0],A[1].round(2),'MB %.2f'%mb[0],'| B %.1f'%B[0],B[1].round(2),'MB %.2f'%mb[1],'| shared x1,c: %.1f dt=%.1f B/A=%.2f'%(L[0],L[1][1]-L[1][0],L[3]/L[2]),L[1][2:].round(2),flush=True)
