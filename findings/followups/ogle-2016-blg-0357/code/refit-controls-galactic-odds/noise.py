"""ML noise: white + fast OU + slow OU, compared by likelihood at the re-fitted event model."""
import sys,json; sys.path.insert(0,'code')
from quiet import quiet; quiet()
from model import *
x=np.array([4.7,-.2535,np.log(56.3),-.018,.108,.03,.035]); start=int(sys.argv[1]); tb=(30.,150.,600.)[start]
F=Fit(jo=.0027,a=.0047**2,tau=2.6,jg=.0047,b=.003**2,taub=tb)
def nl(p):
    F.jo,F.a,F.tau,F.b,F.taub=np.exp(p[0]),np.exp(2*p[1]),np.exp(p[2]),np.exp(2*p[3]),np.exp(p[4]); return -lnnoise(F,x)[0]+.5*((p[4]>np.log(3000))*(p[4]-np.log(3000))**2*100)
p=np.log([.0027,.0047,2.6,.003,tb])
for i in range(2):
    q=minimize(nl,p,method='Nelder-Mead',options=dict(maxiter=220,xatol=.02,fatol=.05)); p=q.x; nl(p); b=best(F,-1,True,n=1,starts=[x]); x=b[1]
print(start,'lnL %.1f'%-q.fun,dict(jo=F.jo,a=F.a**.5,tau=F.tau,b=F.b**.5,taub=F.taub),'x',x.round(4),flush=True)
