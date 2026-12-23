"""Waveform per band with the 16-year phase model; colour of the amplitude; asymmetry; 597 s term; phase-corrected mean magnitudes."""
import json,pickle,glob,numpy as np,pandas as pd
from astropy.io import fits
from tim import *
import oc2,ps1t
O=json.load(open('ocfit.json'));c=np.array(O['4']['coef'])
PH=lambda t:oc2.REF(t)-np.polyval(c,t/1000)
B={k:v for k,v in load().items() if not k.startswith('PS1')};N=pickle.load(open('znew.pkl','rb'))
cut=2460969.7-T0
def cat(L): return tuple(np.concatenate([l[i] for l in L]) for i in range(4))
def blk(b,off): return (b[0],b[1],b[2],b[3]+off)
new={k:tuple(x[v[0]>cut] for x in v) for k,v in N.items()}
bands={'g (ZTF)':[B['ZTF g'],new['new zg437']],'r (ZTF)':[B['ZTF r'],new['new zr437'],new['new zr1482']],'i (ZTF)':[new['new zi437']],'G (Gaia)':[B['Gaia G']],'c (ATLAS)':[B['ATLAS c']],'o (ATLAS)':[B['ATLAS o']]}
exp={'g (ZTF)':30,'r (ZTF)':30,'i (ZTF)':30,'G (Gaia)':45,'c (ATLAS)':30,'o (ATLAS)':30}
P1=ps1t.ps1('tai',floor=.02)
for b,x in zip('griz',(43,40,45,30)): bands[b+' (PS1)']=[P1['PS1 '+b]];exp[b+' (PS1)']=x
out={};
def design(ph,hs): return np.array([f(2*np.pi*h*ph) for h in hs for f in (np.cos,np.sin)])
def fit(L,hs):
    t,y,e,bl=cat([blk(b,1000*i) for i,b in enumerate(L)]);X=design(PH(t),hs);y=y.copy()
    for j in np.unique(bl):
        m=bl==j;w=e[m]**-2.;X[:,m]-=(X[:,m]@w/w.sum())[:,None];y[m]-=w@y[m]/w.sum()
    good=np.ones(len(y),bool)
    for _ in range(4):
        A=(X/e)[:,good];C=np.linalg.inv(A@A.T);q=C@(A@(y/e)[good]);r=(y-q@X)/e;s=r[good].std();good=abs(r)<4*s
    return q,C*max(1,s*s),(r[good]**2).sum()/max(1,s*s),t[good],good.sum(),s
for k,L in bands.items():
    q1,C1,x1,_,n,s=fit(L,(1,));q,C,x,_,n,s=fit(L,(1,2)) if len(cat(L)[0])>25 else (np.r_[q1,0,0],np.diag([*np.diag(C1),0,0]),x1,0,n,s);z=lambda h:np.sinc(h*exp[k]/298.31)
    A1=np.hypot(*q1)/z(1);e1=np.sqrt(np.trace(C1)/2)/z(1);p1=np.arctan2(q1[1],q1[0])/2/np.pi;A2=np.hypot(q[2],q[3])/z(2);e2=np.sqrt((C[2,2]+C[3,3])/2)/z(2);p2=np.arctan2(q[3],q[2])/2/np.pi
    hh=fit(L,(1,.5,1.5));Ah=np.hypot(hh[0][2],hh[0][3]);eh=np.sqrt((hh[1][2,2]+hh[1][3,3])/2);Ah3=np.hypot(hh[0][4],hh[0][5])
    out[k]=dict(n=int(n),A1=A1,e1=e1,ph1=p1,eph=e1/A1/2/np.pi,A2=A2,e2=e2,dphi21=((p2-2*p1+.5)%1)-.5,A597=Ah,e597=eh,A199=Ah3,scatter=s);print(k,{a:round(float(b),3) for a,b in out[k].items()})
# global: common shape for all bands
L=[b for k in ('g (ZTF)','r (ZTF)','i (ZTF)') for b in bands[k]];q,C,x,t,n,s=fit(L,(1,2));q3,C3,x3,*_=fit(L,(1,2,3));print('ZTF gri joint n',n,'adding 3rd harmonic dchi2',round(x-x3,1))
u=np.linspace(0,1,2001);rng=np.random.default_rng(0);R=[]
for v in np.r_[[q],rng.multivariate_normal(q,C,2000)]:
    v=v*np.repeat([1/np.sinc(30/298.31),1/np.sinc(60/298.31)],2);f=v@design(u,(1,2));a,b=u[f.argmax()],u[f.argmin()];F=f-f.mean();fw=(f>(f.max()+f.min())/2).mean();R.append(((a-b)%1,fw,f.max()-f.min()))
R=np.array(R);print('rise fraction %.3f (+-%.3f); fraction of cycle above mid level %.3f+-%.3f; p-p %.3f'%(R[0,0],R[1:,0].std(),R[0,1],R[1:,1].std(),R[0,2]));out['joint']=dict(rise=R[0,0],erise=R[1:,0].std(),fwhm=R[0,1],efwhm=R[1:,1].std(),q=q.tolist(),d3=float(x-x3))
json.dump(out,open('shape.json','w'),indent=1,default=float)
# PS1 mean magnitudes corrected for phase
T=ps1t.T;t=T.bjd_tai-T0;f=q@design(PH(t.values),(1,2));m0=T.m+2.5*np.log10(1+f)
for b,g in T.assign(m0=m0).groupby('band'):
    w=1/np.hypot(np.hypot(g.e,g.sc),.03)**2;print(b,'raw %.3f sd %.3f -> corrected %.3f +- %.3f sd %.3f n %d'%(np.average(g.m,weights=w),g.m.std(),np.average(g.m0,weights=w),g.m0.std()/np.sqrt(len(g)),g.m0.std(),len(g)))
# TAI/UTC test of PS1 header: header start minus file-name time
o=[]
for f in glob.glob('warps/*.fits'):
    a=f.split('.')[-2].split('_');h=fits.getheader(f)['MJD-OBS'];o.append((h,(h-float(a[0]+'.'+a[1]))*86400))
o=np.array(o);print('header minus filename s: before 2012-07 %.2f after %.2f'%(np.median(o[o[:,0]<56109,1]),np.median(o[o[:,0]>56109,1])),o[:,0].min(),(o[:,0]>56109).sum())
print('fddot of cubic fit c/d3',-6e-9*np.array(O['3']['coef'][0]),'Hz/s2',-6e-9*O['3']['coef'][0]/86400**3)
