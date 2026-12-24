"""Neutron-star odds with every assumption listed and varied."""
import numpy as np,contextlib,io,json,itertools
with contextlib.redirect_stdout(io.StringIO()):
    from age_and_mass_evidence import *
def like_mix(key,ages,off=0.):
    D=surf(key);return np.array([like_wd(D,ages,M,1).mean() for M in MD])
def ratio(L,mu,sd,slope,ns):
    mg=np.linspace(1.15,1.369,300);n=np.linspace(1.05,1.369,300);w=(np.exp(-(mg-1.1)/slope)/integ(np.exp(-(n-1.1)/slope),n)) if slope else np.full(300,1/.319)
    mm=np.linspace(1.0,2.4,1400);return integ(nspdf(mm,ns)*np.exp(-.5*((mm-mu)/sd)**2),mm)/integ(w*np.interp(mg,MD,L),mg)
OTHER={'B':(.27,1.),'A':(.47,1.)}   # eccentricity x space velocity x radio/X-ray/gamma-ray silence: the finding's factors, or none
PR=(.3,.4,.5,.6)
def summary(name,vals):
    v=np.array(vals);print(name,'P(NS) median %.2f, 16-84%% %.2f-%.2f, full %.2f-%.2f'%(*np.percentile(v,[50,16,84]),v.min(),v.max()));return [float(x) for x in np.percentile(v,[50,16,84,0,100])]
out={};old=np.random.default_rng(2).uniform(1,10,20000)
for q in(0,.25,.5):   # chance that the visible star's progenitor started lighter and gained mass, so that the age is unconstrained (1-10 Gyr)
    V=[];b=[]
    for i,sl,ns,pr,ot in itertools.product(IF,(.1,None),('young','recycled'),PR,OTHER['B']):
        L=(1-q)*like_mix('BH0.03',np.maximum(AGE['B',i]-.05,.05)[:20000])+q*like_mix('BH0.03',old);B=ratio(L,1.282,.031,sl,ns);b.append(B);V.append(pr*B*ot/(pr*B*ot+1-pr))
    print('WDJ0209 old-progenitor weight',q,'BF median %.1f (%.1f-%.1f)'%(np.median(b),min(b),max(b)));out[f'B{q}']=summary('  WDJ0209+3804',V)
b=[ratio(like_mix('BH0.03',np.maximum(AGE['B',i]-.05,.05)[:20000]),1.282,.031,sl,ns) for i,sl,ns in itertools.product(IF,(.1,None),('young','recycled'))]
hosts={}
for h,key,mu,sd in(('H','AH0.03',1.490,.034),('He','AHe0.03',1.427,.035),('trace',None,1.351,.045)):
    r=[]
    for sl,ns in itertools.product((.1,None),('young','recycled')):
        L=like_mix(key,np.full(100,3.)) if key else np.where(MD<=1.25,.3,1)*np.exp(-.5*((MD-mu)/sd)**2)  # an old 1.29+ companion is dark; lighter ones would still give ~1% of light
        r.append(ratio(L,mu,sd,sl,ns))
    hosts[h]=r;print('WDJ0600 host',h,'M2 %.3f'%mu,'BF',np.round(r,1),'P(NS), prior .4, no other factors:',np.round([.4*x/(.4*x+.6) for x in r],2))
for lab,w in(('finding weights',(.2,.12,.68)),('DA excluded',(0,.12,.88)),('DA certain',(1,0,0)),('pure He certain',(0,1,0)),('trace certain',(0,0,1))):
    V=[]
    for k,pr,ot in itertools.product(range(4),PR,OTHER['A']):
        # weights are prior host weights; average the companion likelihoods over hosts, then form the odds
        sl,ns=list(itertools.product((.1,None),('young','recycled')))[k];num=den=0
        for (h,key,mu,sd),wt in zip((('H','AH0.03',1.490,.034),('He','AHe0.03',1.427,.035),('trace',None,1.351,.045)),w):
            mm=np.linspace(1,2.4,1400);Ln=integ(nspdf(mm,ns)*np.exp(-.5*((mm-mu)/sd)**2),mm)*.034/sd*0+integ(nspdf(mm,ns)*np.exp(-.5*((mm-mu)/sd)**2)/sd,mm);num+=wt*Ln;den+=wt*Ln/hosts[h][k]
        B=num/den;V.append(pr*B*ot/(pr*B*ot+1-pr))
    out['A '+lab]=summary('WDJ0600-2930 '+lab,V)
json.dump(out,open('odds.json','w'),indent=1)
