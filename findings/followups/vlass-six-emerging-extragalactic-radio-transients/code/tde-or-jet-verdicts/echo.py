import numpy as np,pandas as pd,json
from scipy.optimize import brentq
import eqlib
h,k,c,sb=6.626e-27,1.381e-16,2.998e10,5.67e-5;yr=3.156e7
from astropy.cosmology import Planck18 as C
B=lambda nu,T:2*h*nu**3/c**2/np.expm1(h*nu/k/T);n1,n2=8.95e13,6.51e13
U1,U2=309.54e6*10**(-.4*18.70),171.79e6*10**(-.4*17.49);print('uJy/DN',U1,U2)
rg=np.random.default_rng(2)
Tg=np.geomspace(300,3000,400)
def res(n,z,q1,q2):
    D=C.luminosity_distance(z).cgs.value;o=[]
    rat=B(n2*(1+z),Tg)/B(n1*(1+z),Tg)
    for a,b in zip(q1.itertuples(),q2.itertuples()):
        if not(a.yr>(2019.5 if n=='J0738' else 2020.6) and a.yr<(2021 if n=='J0738' else 2025)):continue
        F1=rg.normal(a.d,np.hypot(a.e,a.ectl)*.8,4000)*U1;F2=rg.normal(b.d,np.hypot(b.e,b.ectl)*.8,4000)*U2;ok=(F1>0)&(F2>0);r=F2[ok]/F1[ok];T=np.interp(r,rat[::-1],Tg[::-1]);Om=F2[ok]*1e-29/B(n2*(1+z),T)*(1+z)**-1/1.;# F=(1+z) pi B R^2/D^2
        R=np.sqrt(F2[ok]*1e-29*D**2/((1+z)*np.pi*B(n2*(1+z),T)));L=4*np.pi*R**2*sb*T**4;p=lambda x:np.percentile(x,[16,50,84])
        o.append((a.yr,np.median(F1),np.median(F2),*p(T),*np.log10(p(L)),*np.log10(p(R))))
    o=np.array(o);print(n,'z',z,'D %.0f Mpc'%(D/3.0857e24))
    for x in o:print('  %.2f dF1 %.0f dF2 %.0f uJy  T %.0f %.0f %.0f  logL %.2f %.2f %.2f  logR %.2f %.2f %.2f'%tuple(x))
    t=(o[:,0]-o[0,0])*yr/(1+z);print('  E_IR over window %.2e erg'%np.trapezoid(10**o[:,7],t));return o,D
G=lambda n:(pd.read_csv(f'wise/{n}_forced_w1.csv'),pd.read_csv(f'wise/{n}_forced_w2.csv'))
J={}
a,b=G('J0006')
for z in(.15,.19,.24):J[f'J0006_{z}']=res('J0006',z,a,b)[0].tolist()
# binned echo, 2020.6-2021.95 vs 2022.4-2023.9
for lo,hi in((2020.6,2022.),(2022.,2024.)):
    F=[]
    for q,u in((a,U1),(b,U2)):
        s=q[(q.yr>lo)&(q.yr<hi)];w=np.hypot(s.e,s.ectl)**-2.;F.append(((s.d*w).sum()/w.sum()*u,w.sum()**-.5*u))
    z=.19;x=rg.normal(*F[0],9000);y=rg.normal(*F[1],9000);T=np.interp(y/np.maximum(x,1e-3),(B(n2*(1+z),Tg)/B(n1*(1+z),Tg))[::-1],Tg[::-1]);print('J0006 bin',lo,hi,F,'T',np.percentile(T,[2.5,16,50,84,97.5]).round());J[f'bin{lo}']=np.percentile(T,[16,50,84]).tolist()
a,b=G('J0738');J['J0738']=res('J0738',.198,a,b)[0].tolist()
print('equipartition')
def eq(n,z,F,nu,t,p=2.7,**kw):
    eqlib.D=C.luminosity_distance(z).cgs.value;eqlib.z=z;eqlib.d28=eqlib.D/1e28;r=eqlib.fp(F,nu,p,**kw);be=r['R']/3e10/(t*yr/(1+z));print(n,'z',z,'F',F,'nu',nu,'R %.1e E %.1e n %.0f B %.2f beta %.3f (t %.1f yr)'%(r['R'],r['E'],r['n'],r['B'],be,t));return dict(z=z,F=F,nu=nu,**{k:float(v) for k,v in r.items()},beta=float(be),t=t)
O=[]
for z in(.15,.19,.24):
    for nu,F in((3,3.5),(5,4.5),(10,8)):O.append(eq('J0006 E3',z,F,nu,2024.735-2020.4))
O.append(eq('J0006 E2',.19,3.,3.5,2022.14-2020.4));O.append(eq('J0738 E2',.198,5.5,3,2021.86-2018.6));O.append(eq('J0738 E2 from IR',.198,3.4,3,2021.86-2020.));O.append(eq('J2202 E4',.121,8.2,2.5,8.));O.append(eq('J0847',.125,2.2,3,2.5));O.append(eq('J1526',.094,2.9,1.7,2.8));O.append(eq('J1346',.075,4.1,3,5))
for x in((.1,.1),(.1,.001)):eq(f'J0006 micro {x}',.19,4.5,5,4.3,ee=x[0],eB=x[1])
def al(a,ea,na,b,eb,nb):print('alpha %.2f+-%.2f'%(np.log(b/a)/np.log(nb/na),np.hypot(ea/a,eb/b)/np.log(nb/na)))
print('J0006 1.656-3 2022');al(1.36,.215,1.656,2.81,.2,3);print('0.888-3 2024.7');al(1.0,.2,.888,3.54,.3,3);print('J0847 1.656-3 2021.9');al(1.8,.25,1.656,2.21,.16,3);print('J1526 2022');al(2.92,.32,1.656,2.1,.19,3)
json.dump(dict(echo=J,eq=O),open('raw/echo.json','w'),default=float)
for n,F,z in(('J2202',8.2,.121),('J1346',4.15,.075),('J0006',3.54,.19),('J0738',5.5,.198),('J0847',2.21,.125),('J1526',2.1,.0945)):D=C.luminosity_distance(z).cgs.value;print(n,'nuLnu(3GHz) %.1e'%(F*1e-26*4*np.pi*D*D*3e9),'X-ray per 1e-13: %.1e'%(1e-13*4*np.pi*D*D))
