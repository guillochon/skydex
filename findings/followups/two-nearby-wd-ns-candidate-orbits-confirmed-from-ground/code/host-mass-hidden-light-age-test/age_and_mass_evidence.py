"""Progenitor clock, kicks, ephemeris and neutron-star odds. Priors are stated in the code and varied."""
import numpy as np,json
from white_dwarf_fit import m2
rng=np.random.default_rng(7);J=json.load(open('companion_grid.json'))
# --- progenitor lifetime (zero-age MS to white dwarf, approximate solar-metallicity tracks) and three initial-final mass relations
LM=np.log10([1.0,1.25,1.5,1.75,2.0,2.5,3.0,3.5,4.0,5.0,7.0]);LL=np.log10([11.6,5.1,2.95,1.95,1.32,.76,.46,.30,.21,.115,.050])
life=lambda m:10**np.interp(np.log10(m),LM,LL)
IF={'Cummings18':([.83,2.85,3.6,7.2],[.555,.717,.857,1.24]),'El-Badry18':([.95,2.75,3.54,5.21,8.],[.50,.67,.81,.91,1.37])}
def total_age(m1,s,cool,ifmr,scat=.03,n=200000):
    mf=rng.normal(m1,np.hypot(s,scat),n);x,y=IF[ifmr];mi=np.interp(mf,y,x);return life(np.clip(mi,1,7))+cool
def pct(a):return '%.2f (%.2f-%.2f; 95%% upper %.2f)'%tuple(np.percentile(a,[50,16,84,95]))
AGE={}
for n,m,s,c in(('B',.677,.03,.26),('B spectroscopic',.751,.03,.30),('A H',.804,.03,2.65),('A He',.722,.03,2.34),('A trace',.63,.04,1.75)):
    for i in IF:
        a=total_age(m,s,c,i);AGE[n,i]=a;print(n,i,'total age Gyr',pct(a))
# --- minimum cooling age vs mass from joint fit: chi2 as function of (M2, age)
def surf(key):
    o=np.array(J[key]);D={}
    for M in np.unique(o[:,0]):
        q=o[o[:,0]==M];D[M]=(q[:,6],q[:,2],q[:,1])
    return D
def like_wd(D,ages,M,cap):
    """likelihood relative to best dark fit at mass M (grid) and companion cooling age"""
    a,c,T=D[M];k=np.argsort(a,kind='stable');a,c=a[k],c[k]
    # below the end of the track (log L<-4.5) the star is taken as dark: use the coolest entries
    x=np.interp(ages,a,c);dark=c[np.argmin(T[k])] ;x=np.where(ages>=a.max(),dark,x);return np.exp(-.5*x)
MD=np.array([1.15,1.20,1.25,1.29,1.31,1.33,1.35,1.369])
def integ(y,x):return np.trapezoid(y,x)
def nspdf(m,kind):
    g=lambda u,s:np.exp(-.5*((m-u)/s)**2)/s/2.5066
    return {'young':g(1.35,.10),'recycled':.57*g(1.393,.064)+.43*g(1.807,.177)}[kind]
def bf(key,f,ef,m1,s1,ages,wdslope,ns):
    D=surf(key);L=np.array([like_wd(D,ages,M,1).mean() for M in MD]);mg=np.linspace(1.15,1.369,300);
    w=np.exp(-(mg-1.1)/wdslope) if wdslope else np.ones_like(mg);w=w/integ(np.exp(-(np.linspace(1.05,1.369,300)-1.1)/wdslope) if wdslope else np.ones(300),np.linspace(1.05,1.369,300))
    Lwd=integ(w*np.interp(mg,MD,L),mg)
    # neutron star: dark; same photometry; mass likelihood from f and host
    mm=np.linspace(1.0,2.4,1400);mu=m2(f,m1);sd=np.hypot(m2(f+ef,m1)-mu,m2(f,m1+s1)-mu);Lns=integ(nspdf(mm,ns)*np.exp(-.5*((mm-mu)/sd)**2),mm)
    return Lns/Lwd,mu,sd
CASES=[('B, photometric host','BH0.03',.549,.0135,.677,.033,('B',)),('A, H host','AH0.03',.629,.016,.804,.034,('A H',)),('A, He host','AHe0.03',.629,.016,.722,.035,('A He',))]
for lab,key,f,ef,m1,s1,ag in CASES:
    for i in IF:
        for sl in(.1,None):
            for ns in('young','recycled'):
                a=np.maximum(AGE[ag[0],i]-.05,.05)[:20000];b,mu,sd=bf(key,f,ef,m1,s1,a,sl,ns);print(lab,i,'WD mass slope',sl,'NS',ns,'M2 %.3f(%.3f) BF(NS/WD) mass+light+age %.2f'%(mu,sd,b),' P(NS) for prior .3/.5/.6: '+'/'.join('%.2f'%(p*b/(p*b+1-p)) for p in(.3,.5,.6)))
# mass-only BF (no light/age): very old companion
    for sl in(.1,None):
        b,_,_=bf(key,f,ef,m1,s1,np.full(100,12.),sl,'young');print('   ',lab,'mass only, slope',sl,'BF %.2f'%b)
