"""Injected events at the real epochs with the fitted noise. True |piE|=.107 along the measured direction; masses vary via thE. Both u0 signs refitted."""
import sys,json; sys.path.insert(0,'code')
from quiet import quiet; quiet()
from model import *
import time
k=int(sys.argv[1]); LIM=float(sys.argv[2]); t0=time.time(); NZ=dict(jo=.00225,a=.0043**2,tau=1.14,jg=.0047,b=.00246**2,taub=74.)
F=Fit(**NZ); F.white(); K=kernel(to,NZ['a'],NZ['tau'],NZ['b'],NZ['taub'])+np.diag(eo**2+NZ['jo']**2); L=np.linalg.cholesky(K); sa=1.09   # sqrt of astrometric chi2_nu
X0=np.array([4.7,-.2535,4.036,-.017,.104,.034,.038]); R=[]; rng=np.random.default_rng(100+k); W0=dict(jo=.0061,jg=.0047); Fw=Fit(**W0); Fw.white()
C5=np.array([0,0,.03,-4.9,-4.8]); i=0
while time.time()-t0<LIM:
    M=(0.,.3,.6,1.35,2.)[i%5]; sg=-1 if rng.random()<.5 else 1; i+=1; x=X0.copy(); x[1]*=-sg; th=M*KAPPA*np.hypot(x[3],x[4])
    A1=amag(*traj(to,On,Oe,x[0],x[1],np.exp(x[2]),x[3],x[4]))[0]; A2=amag(*traj(tg,Gn,Ge,x[0],x[1],np.exp(x[2]),x[3],x[4]))[0]
    F.mo=-2.5*np.log10((1-x[5])*A1+x[5])+L@rng.normal(size=len(to)); F.mg=-2.5*np.log10((1-x[6])*A2+x[6])+rng.normal(size=len(tg))*np.hypot(eg,NZ['jg'])
    F.w=M5@C5+th*F.kern(x)+rng.normal(size=len(w))*ew*sa; Fw.mo,Fw.mg,Fw.w=F.mo,F.mg,F.w; o=dict(M=M,sg=sg)
    for nm,G in (('two',F),('white',Fw)):
        for s in (-1,1):
            q=x.copy(); q[1]=abs(q[1])*s; b=best(G,s,True,n=2,starts=[q],seed=i); r,t,e,_,_=G.ast(b[1]); p=np.hypot(b[1][3],b[1][4]); o[f'{nm}{s}']=(b[0],t,p,b[1][3],b[1][4],t/KAPPA/p,e)
    M_=(F.w*0); W=1/ew; c,*_=np.linalg.lstsq(M5*W[:,None],F.w*W,rcond=None); o['c5']=float((((F.w-M5@c)*W)**2).sum()); R.append(o)
json.dump(R,open(f'inj{k}.json','w')); print(k,len(R))
