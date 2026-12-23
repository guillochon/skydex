"""Synchrotron self-absorption fit and equipartition for AT 2021yky. Run in the work folder."""
import json
import numpy as np
from scipy.optimize import brentq
from scipy.special import gamma as Ga
z=.076;D=346.4*3.0857e24;d28=D/1e28;c=2.99792458e10;day=86400.
def shape(nu,n1,p):  # homogeneous SSA slab
    t=(nu/n1)**(-(p+4)/2);return nu**2.5*(-np.expm1(-t))
def slope(x,p):t=x**(-(p+4)/2);return 2.5-(p+4)/2*t/np.expm1(t)
def peak(alpha,p,nu0=3.,S0=4.15):
    x=brentq(lambda x:slope(x,p)-alpha,.05,5);n1=nu0/x;g=np.linspace(.5*nu0,60*n1/3+20,20000);s=shape(g,n1,p);i=s.argmax();return g[i],S0*s[i]/shape(nu0,n1,p),n1
def bd(F,nu,p,ee=.1,eB=.1,fA=1.,fV=4/3):  # Barniol Duran+13, Newtonian, nu_m<nu_a=nu_p; F mJy nu GHz
    k=13+2*p;n=nu/10;gm=2.;xi=1+1/ee;eps=(eB/ee)/(6/11.)
    R=1e17*(21.8*525**(p-1))**(1/k)*gm**((2-p)/k)*F**((6+p)/k)*d28**(2*(p+6)/k)/n*(1+z)**(-(19+3*p)/k)*fA**(-(5+p)/k)*fV**(-1/k)*4**(1/k)*xi**(1/k)*eps**(1/17)
    E=1.3e48*21.8**(-2*(p+1)/k)*(525**(p-1)*gm**(2-p))**(11/k)*F**((14+3*p)/k)*d28**(2*(3*p+14)/k)/n*(1+z)**(-(27+5*p)/k)*fA**(-3*(p+1)/k)*fV**(2*(p+1)/k)*4**(11/k)*xi**(11/k)*(11/17*eps**(-6/17)+6/17*eps**(11/17))
    return R,E
def ch(F,nu):  # Chevalier 98 p=3 equal e/B, f=.5
    R=8.8e15*(F/1e3)**(9/19)*(D/3.0857e24)**(18/19)/(nu*(1+z)/5);B=.58*(F/1e3)**(-2/19)*(D/3.0857e24)**(-4/19)*(nu*(1+z)/5);U=2*B*B/8/np.pi*4*np.pi/3*.5*R**3*0+B*B/8/np.pi/.1*4*np.pi/3*.5*R**3
    return R,B,U
m=9.109e-28;e=4.803e-10
def fp(F,nu,p,ee=.1,eB=.1,gm=2.,fA=1.,fV=4/3,full=False,ph=1.):
    Fc=F*1e-26;n=nu*1e9*(1+z)
    def E(lr):
        R=10**lr;g=max(Fc*D**2*3/(np.pi*R**2*fA*(1+z)*2*n**2*m),1e-9);B=2*np.pi*m*c*n/(e*g*g)
        Na=Fc*D**2*4*np.pi/(1+z)/(3**.5*ph*e**3*B/(m*c*c));N=Na*(g/gm)**(p-1);Ee=N*gm*m*c*c*(p-1)/(p-2);V=fV*np.pi*R**3;Eb=B*B/8/np.pi*V
        return Ee,Eb,g,B,N,V
    # choose R where E_B/E_e = eB/ee
    from scipy.optimize import brentq
    lr=brentq(lambda x:np.log((E(x)[1]*ee)/(E(x)[0]*eB)),14,20);Ee,Eb,g,B,N,V=E(lr);return dict(R=10**lr,E=Ee*(1+1/ee)*1+Eb if 0 else Ee/ee,g=g,B=B,n=N/V,Emin=Ee+Eb)
if __name__=="__main__":
    rg=np.random.default_rng(7);N=4000;T=60515.366-59481.9;o=[]
    def summ(o,k):a=np.percentile([x[k] for x in o],[5,16,50,84,95]);return a
    for i in range(N):
        a=rg.normal(1.59,.25);p=rg.uniform(2.3,3.2);S=rg.normal(4.15,.25)
        if not .2<a<2.45:continue
        try:nu,F,n1=peak(a,p,3.,S)
        except ValueError:continue
        r=fp(F,nu,p);K=S/shape(3.,n1,p);t=T/(1+z)*day
        o.append(dict(nu=nu,F=F,R=r['R'],E=r['E'],n=r['n'],B=r['B'],b=r['R']/c/t,s137=K*shape(1.3675,n1,p),s94=K*shape(.9435,n1,p),b300=r['R']/c/((T-300)/(1+z)*day),b600=r['R']/c/((T-600)/(1+z)*day),b821=r['R']/c/((T-821)/(1+z)*day)))
    print(len(o));res={}
    for k in o[0]:a=summ(o,k);res[k]=list(map(float,a));print(k,['%.3g'%x for x in a])
    s=np.array([x['s137'] for x in o]);obs=rg.normal(1.835,.157*1.0,len(s))/rg.normal(1,.07,len(s));print('rise factor 1.37',np.percentile(obs/s,[2.5,16,50,84,97.5]),'P(no rise)',(obs<s).mean())
    s=np.array([x['s94'] for x in o]);obs=rg.normal(.652,.179,len(s));print('943 earlier obs/pred',np.percentile(obs-s,[2.5,16,50,84,97.5]),(obs>s).mean())
    print('grid');G=[]
    for nu,F in((4.4,5.5),(7,9.),(10,14.),(20,28.),(20,85.)):
        r=fp(F,nu,2.7);t=T/(1+z)*day;g=(nu,F,r['R'],r['E'],r['n'],r['R']/c/t,r['R']/c/((T-600)/(1+z)*day),r['R']/c/((T-821)/(1+z)*day));G.append(g);print(['%.3g'%x for x in g])
    for ee,eB in((.1,.1),(.1,.01),(.1,.001)):r=fp(5.5,4.4,2.7,ee,eB);print('micro',ee,eB,{k:'%.2e'%v for k,v in r.items()})
    r=fp(5.5,4.4,2.7,fA=.1**1,fV=4/3*.1);print('fA .1',{k:'%.2e'%v for k,v in r.items()})
    json.dump(dict(mc=res,grid=G),open('raw/mc.json','w'))
