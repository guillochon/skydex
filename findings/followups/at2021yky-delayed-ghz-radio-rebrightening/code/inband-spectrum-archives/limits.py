import pandas as pd,numpy as np
from scipy.stats import poisson,binomtest
for b,zp,nu in(('w1',309.54,8.82e13),('w2',171.79,6.51e13)):
    t=pd.read_csv(f'raw/wise_{b}.csv');pre=t[t.mjd<59440];w=lambda x:((x.f/x.e2**2).sum()/(1/x.e2**2).sum(),(1/x.e2**2).sum()**-.5);m0,e0=w(pre)
    vega=15.14 if b=='w1' else 15.15;Fh=zp*10**(-.4*vega)
    for n,s in(('all post',t[t.mjd>59500]),('late>500d',t[t.mjd>59980]),('+92d',t[(t.mjd>59500)&(t.mjd<59700)])):
        m,e=w(s);x=m/m0-1;ex=np.hypot(e,e0)/m0;L=1.436e55/1.076*nu*Fh*1e-23
        print(b,n,len(s),'excess %.3f +- %.3f'%(x,ex),'3sig UL frac %.3f'%(max(x,0)+3*ex),'nuLnu host %.2e UL %.2e'%(L,L*(max(x,0)+3*ex)))
d=pd.read_csv('ztf/yky.csv');d=d[d.catflags==0]
for (o,f),g in d.groupby(['oid','filtercode']):
    if len(g)<100:continue
    pre=g[g.mjd<59440];F=10**(-.4*(g.mag-pre.mag.median()));sc=F[g.mjd<59440].std()
    for a,b in((59750,59990),(60050,60350),(60400,60750),(60750,61000)):
        k=(g.mjd>a)&(g.mjd<b);print(o,f,a,b,k.sum(),'excess frac %.4f +- %.4f'%(F[k].mean()-F[g.mjd<59440].mean(),sc*np.sqrt(1/max(k.sum(),1)+1/len(pre))))
    yr=pre.groupby(((pre.mjd-58200)//365)).mag.agg(['median','std','count']);print(yr.round(3).to_string())
print('Xray P late',poisson.sf(6,2.31),'early',poisson.sf(10,7.51),'all',poisson.sf(17,9.82),'late vs early binom',binomtest(7,18,7569/34745,alternative='greater').pvalue)
# scintillation (Walker 98) nu0 range
for n0 in(6,8,10,15):
    for nu in(1.37,3.):
        thF0=2.35e4*1**.5*0+4*(8/n0)**1.1;R=1.3e17;th=R/(346.4*3.0857e24/1.076**2)*206265e6*1;tr=thF0*(n0/nu)**2.2;m=(nu/n0)**(17/30)*min(1,(tr/th)**(7/6));print('nu0',n0,nu,'theta %.0f thr %.0f uas m %.2f'%(th,tr,m))
