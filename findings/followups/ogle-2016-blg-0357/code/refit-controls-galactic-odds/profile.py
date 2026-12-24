"""chi2 profiles: fixed mass for each noise model (min over u0 sign), and photometry-only profile in piE,N"""
import sys,json,os; sys.path.insert(0,'code')
if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)),'ogle.csv')): os.chdir(os.path.dirname(os.path.abspath(__file__)))
from quiet import quiet; quiet()
from model import *
N=dict(white=dict(jo=.0061,jg=.0047),two=dict(jo=.00225,a=.0043**2,tau=1.14,jg=.0047,b=.00246**2,taub=74.)); nm=sys.argv[1]; F=Fit(**N[nm]); out={}
def bm(M,sg,x):
    def fun(v): return np.concatenate(F.phot(v)+(F.ast(v,th=M*KAPPA*np.hypot(v[3],v[4]))[0],))
    lo,hi=LO.copy(),HI.copy(); lo[1],hi[1]=(1e-3,1) if sg>0 else (-1,-1e-3); q=least_squares(fun,x,bounds=(lo,hi),x_scale=SC,max_nfev=60); return 2*q.cost,q.x
Ms=[.1,.2,.3,.4,.5,.6,.7,.8,.9,1,1.1,1.2,1.35,1.5,1.7,1.9,2.1,2.4,2.8,3.3,4,5]
for sg,x in ((-1,[4.8,-.2525,4.04,-.017,.1,.04,.045]),(1,[4.9,.238,4.04,.004,.1,.04,.045])):
    x=np.array(x); out[f'{sg}']=[]
    for M in Ms: c,x=bm(M,sg,x); out[f'{sg}'].append(c)
m=min(map(min,out.values())); print(nm,'M',Ms); [print(k,[round(z-m,1) for z in v]) for k,v in out.items()]
ph=[]
for pN in np.arange(-.2,.46,.05):
    b=min((best(F,s,False,n=3,fix={3:pN},starts=[[4.9,s*.245,4.04,pN,.11,.05,.05]]) for s in (-1,1)),key=lambda q:q[0]); ph.append((pN,b[0],b[1][4]))
z=min(p[1] for p in ph); print('phot-only piN,dchi2,piE',[(round(a,2),round(c-z,1),round(d,3)) for a,c,d in ph])
json.dump(dict(Ms=Ms,prof=out,phot=[tuple(map(float,p)) for p in ph]),open(f'prof_{nm}.json','w'))
