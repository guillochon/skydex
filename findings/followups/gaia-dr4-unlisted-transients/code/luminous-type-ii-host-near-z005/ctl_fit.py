import json,csv,glob,sys,numpy as np;sys.path.insert(0,'s')
import spx_phot2 as M
from scipy.optimize import nnls
from concurrent.futures import ProcessPoolExecutor
C=json.load(open('ctl.json'))
def setup(i):
    c=C[i];R=list(csv.DictReader(open(f'ctl/ls{i}.csv')));k=np.cos(np.radians(c['dec']));f=lambda s:np.hypot((float(s['ra'])-c['ra'])*k,float(s['dec'])-c['dec'])*3600
    R=[r for r in R if float(r['flux_z'] or 0)>8 or f(r)<3];R.sort(key=f);R=sorted(R[:3],key=lambda r:-float(r['flux_r'])*(f(r)<3))[:1]+[r for r in R if f(r)>4];return R
def job(a):
    i,fn=a;S=setup(i);M.S[:]=S;return i,M.one(fn)
TT=[]
for i in range(1,13):
    a=np.loadtxt(f'tpl/f{i:03d}.dat');fn=a[:,1]*a[:,0]**2;w=a[:,0]/1e4;TT.append((w,fn/np.interp(1.,w,fn)))
CU=[np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(w))]) for w,f in TT]
def zfit(l,dl,F,e,ph,zs=np.arange(0,.30,.004)):
    y=np.r_[[p[2] for p in ph],F];er=np.r_[[.03*p[2] for p in ph],e];out=[]
    for z in zs:
        A=[]
        for (w,_),cu in zip(TT,CU):
            I=lambda c,d:(np.interp((c+d/2)/(1+z),w,cu)-np.interp((c-d/2)/(1+z),w,cu))/d*(1+z)
            A.append(np.r_[[I(p[0],p[1]) for p in ph],sum(q*I(l+o*dl,.55*dl) for o,q in((-.5,.24),(0,.52),(.5,.24)))])
        A=np.array(A).T;b=1e9
        for sc in np.arange(.85,1.151,.05):
            B=A.copy();B[len(ph):]*=sc;r=nnls(B/er[:,None],y/er)[1]**2+((sc-1)/.07)**2;b=min(b,r)
        out.append(b)
    return zs,np.array(out)
if __name__=='__main__':
    ids=[int(x) for x in sys.argv[1].split(',')];J=[(i,f) for i in ids for f in sorted(glob.glob(f'ctl/{i}/*.fits'))]
    with ProcessPoolExecutor(3) as p:R=[(i,q) for i,q in p.map(job,J,chunksize=16) if q and 'err' not in q]
    rng=np.random.default_rng(2)
    for i in ids:
        q=[x for k,x in R if k==i and x['c2']<2.5];S=setup(i)[0];l,dl,F,e,c2=[np.array([x[k] for x in q]) for k in('lam','dl','gal','egal','c2')]
        e=np.sqrt(e**2*np.maximum(c2,1)+15**2)
        ph=[(c,w,float(S['flux_'+b])*3.631) for b,c,w in(('g',.4826,.135),('r',.6432,.142),('z',.9178,.15))]
        for tag,add in(('native',0),('noise as host',1)):
            F2,e2=F,e
            if add: # degrade to the host's fractional error (77/620 of flux)
                t=np.maximum((.125*F)**2-e**2,0)**.5;F2=F+rng.normal(size=len(F))*t;e2=np.hypot(e,t)
            zs,c=zfit(l,dl,F2,e2,ph);j=c.argmin();ok=zs[c<c.min()+9];zt=C[i]['z']
            print(f"{i} ztrue={zt:.3f} {tag:13s} N={len(q)} zfit={zs[j]:.3f} 3sig {ok.min():.3f}-{ok.max():.3f} chi2/N={c.min()/len(q):.2f} dchi2 at true={np.interp(zt,zs,c)-c.min():.1f} .048={np.interp(.048,zs,c)-c.min():.0f} .172={np.interp(.172,zs,c)-c.min():.0f}",flush=True)
