"""Companion types: white dwarf light (Montreal tracks) folded into the astrometric mass likelihood."""
import numpy as np,json,sys
D='montreal/Table_Mass_';MS=[.8,.85,.9,.95,1.,1.05,1.1,1.15,1.2,1.25,1.3,1.334]
def tr(m):
    o={};k=None
    for l in open(D+('%.3f'%m if m==1.334 else '%.2f'%m)):
        s=l.split()
        if 'grid' in l:k='He' if 'elium' in l else 'H';o[k]=[]
        elif len(s)>40 and s[0][0].isdigit():o[k].append((float(s[-1])/1e9,float(s[-12]),float(s[0])))
    return {k:np.array(sorted(v)) for k,v in o.items()}
TR={m:tr(m) for m in MS}
def MG(m,age,atm):
    v=[]
    for q in MS:
        a=TR[q].get(atm)
        v.append(np.nan if a is None or len(a)==0 else np.interp(age,a[:,0],a[:,1]) if age<=a[-1,0] else a[-1,1])
    v=np.array(v);k=np.isfinite(v);return np.interp(m,np.array(MS)[k],v[k])
tag=sys.argv[1] if len(sys.argv)>1 else 'all';c=np.load(f'post_{tag}.npy');lm=c[:,6];m1=.84;MG1=19.360-5*np.log10(100/np.median(c[:,7]))
h,b=np.histogram(lm,60,range=(-.3,.9),density=True);x=(b[1:]+b[:-1])/2;from scipy.ndimage import gaussian_filter1d as gf;h=gf(h,1.2);r=json.load(open(f'r_{tag}.json'))
L=lambda m:np.interp(np.log10(m),x,h,left=0,right=0)     # flat-in-log prior, so posterior is proportional to likelihood
g=lambda m,be:(m1+m)**(1/3)*(m/(m1+m)-be);mm=np.linspace(.1,8,4000);inv=lambda s:np.interp(s,g(mm,0),mm)
print('MG primary %.2f'%MG1);out={}
for atm in('H','He'):
    for age in(3.,4.8,6.5,9.):
        row=[]
        for m in(1.0,1.1,1.2,1.25,1.3,1.334,1.37):
            be=1/(1+10**(.4*(MG(m,age,atm)-MG1)));row.append((m,round(be,3),round(float(L(inv(g(m,be)))/h.max()),2)))
        out[f'{atm}{age}']=row;print(atm,age,'Gyr (M, light fraction, relative likelihood)',row)
t=lambda f,a,b:np.trapezoid([f(m) for m in np.linspace(a,b,200)],np.linspace(a,b,200))/(b-a)
wd=np.mean([t(lambda m:L(inv(g(m,1/(1+10**(.4*(MG(m,ag,at)-MG1)))))),.9,1.37) for at in('H','He') for ag in(4.8,6.5,9)]);G=lambda m,u,s:np.exp(-.5*((m-u)/s)**2)
nsm=np.linspace(1.17,2.2,400);w=.65*G(nsm,1.35,.09)/.09+.35*G(nsm,1.75,.2)/.2;ns=(w*L(nsm)).sum()/w.sum();gap=t(L,2.2,5);bh=t(L,5,20)
print('mean likelihoods relative to peak: WD(.9-1.37) %.2f NS %.2f 2.2-5 %.4f 5-20 %.5f'%tuple(np.array([wd,ns,gap,bh])/h.max()));print('P(M2>1.38) dark, flat log prior',(lm>np.log10(1.38)).mean(),'>2.2',(lm>np.log10(2.2)).mean(),'>3',(lm>np.log10(3)).mean())
print('companion = close pair of two equal white dwarfs')
for atm in('H','He'):
    for q in(.60,.65,.70,.75):
        a=[]
        for l in open('montreal/Table_Mass_%.2f'%q):
            s=l.split()
            if 'grid' in l:k='He' if 'elium' in l else 'H'
            elif len(s)>40 and s[0][0].isdigit() and k==atm:a.append((float(s[-1])/1e9,float(s[-12])))
        a=np.array(sorted(a));z=[]
        for age in(4.8,8.,12.):
            f=2*10**(-.4*(np.interp(age,a[:,0],a[:,1])-MG1));be=f/(1+f);z.append((age,round(be,2),round(float(L(inv(g(2*q,be)))/h.max()),3)))
        print(atm,'2 x',q,z)
