import numpy as np,pandas as pd,json,pickle,sys,warnings;warnings.simplefilter('ignore')
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
import oc2,ps1t;from tim import T0;import sed as SE
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
D=pd.read_csv(sys.argv[1]+'/phases.csv');col={'PS1':'#0f766e','Gaia':'#b45309','ATLAS':'#9ca3af','ZTF':'#1d4ed8','ZTF 2026':'#be123c'}
F,ax=plt.subplots(2,2,figsize=(11,7.4),gridspec_kw=dict(hspace=.33,wspace=.24));a=ax[0,0]
O=json.load(open('ocfit.json'));y=np.linspace(2010,2027,300);x=(y-2020.4148)*.36525
s=-.47
for k,g in D.groupby('survey'): a.errorbar(g.year,g.phase_counted-s,g.err,fmt='o',ms=4.5,color=col[k],label={'PS1':'Pan-STARRS (new)','ZTF 2026':'ZTF 2026 (new)'}.get(k,k),zorder=3 if k!='ATLAS' else 2)
a.axhline(0,color='#1d4ed8',lw=1,ls=':',label='steady rate fitted to ZTF 2018-2025')
a.plot(y,np.polyval(O['2']['coef'],x)-s,color='k',lw=1.2,label='one steady rate, 2010-2026');a.plot(y,np.polyval(O['3']['coef'],x)-s,color='k',lw=1,ls='--',label='rate that changes')
c=(.0072-.0087,.5974-.7473,.2093);xx=x*1000;a.plot(y,-(c[0]*1e-3*xx+.5*c[1]*1e-6*xx**2+c[2]*1e-9*xx**3/6),color='#a21caf',lw=1,ls='-.',label='earlier follow-up, changing rate')
a.set_ylim(-.3,1.95);a.set_xticks(range(2010,2028,4));a.set_ylabel('maximum arrives late by (cycles)');a.set_title('Time of maximum over 16 years',loc='left');a.legend(fontsize=7,frameon=False)
a=ax[0,1];co=np.array(O['4']['coef']);PH=lambda t:oc2.REF(t)-np.polyval(co,t/1000);q=np.array(json.load(open('shape.json'))['joint']['q']);u=np.linspace(-.5,1.5,300);mod=lambda p:q@np.array([np.cos(2*np.pi*p),np.sin(2*np.pi*p),np.cos(4*np.pi*p),np.sin(4*np.pi*p)])
P=ps1t.ps1('tai')
def two(p,f,e,**k): p=(p+.5)%1-.5;a.errorbar(np.r_[p,p+1],np.r_[f,f],np.r_[e,e],fmt='o',**k)
for b,m in zip('gri',('#0f766e','#5eaaa2','#94a3b8')): t,f,e,_=P['PS1 '+b];p=PH(t);o=np.average(f-mod(p),weights=e**-2.);two(p,1.35+f-o,e,color=m,ms=3.5,lw=.7,label=f'Pan-STARRS {b} 2010-13 (+0.35)')
N=pickle.load(open('znew.pkl','rb'));pp=[];ff=[];ee=[]
for k,(t,f,e,_) in N.items():
    m=t>1969;f=f[m]-np.average(f[m],weights=e[m]**-2.);pp+=[*(PH(t[m])%1)];ff+=[*f];ee+=[*e[m]]
pp,ff,ee=map(np.array,(pp,ff,ee));b=(pp*10).astype(int);g=[(np.average(pp[b==i],weights=ee[b==i]**-2.),np.average(ff[b==i],weights=ee[b==i]**-2.),(ee[b==i]**-2.).sum()**-.5) for i in range(10)];g=np.array(g).T;two(g[0],1+g[1],g[2],color='#be123c',ms=4.5,lw=1,label='ZTF gri 2025.8-2026.6, binned')
a.plot(u,1.35+mod(u),'k',lw=.9);a.plot(u,1+mod(u),'k',lw=.9);a.set_ylim(.65,2.15);a.set_xlim(-.55,1.55);a.set_xlabel('cycle (two 298.3 s cycles shown)');a.set_ylabel('relative brightness');a.set_title('Two data sets not used before',loc='left');a.legend(fontsize=6.5,frameon=False,ncol=2,loc='upper center',columnspacing=1)
a=ax[1,0];lam=SE.L*1e8;f=10**(-.4*(SE.m+48.6))*1e29;a.errorbar(lam,f,.921*SE.e*f,fmt='o',color='#0f766e',ms=5,zorder=4,label='GALEX NUV, Pan-STARRS + ZTF griz')
from scipy.interpolate import interp1d
w=np.geomspace(2100,9500,200)*1e-8;sv=SE.L
for T,E0,c0,ls in ((24000,.25,'k','-'),(40000,.25,'#be123c','--'),(100000,.25,'#be123c',':'),(11600,0,'#9ca3af','-')):
    d=SE.m-SE.bb(T)-SE.A*E0;ww=1/SE.e**2;z=(d*ww).sum()/ww.sum();SE.L=w;A=np.interp(1/w,1/sv[::-1],SE.A[::-1]);mm=SE.bb(T)+A*E0+z;SE.L=sv;a.plot(w*1e8,10**(-.4*(mm+48.6))*1e29,color=c0,ls=ls,lw=1.1,label=f'{T:,} K, E(B-V) = {E0:.2f}')
a.set_xscale('log');a.set_yscale('log');a.set_xticks([2500,4000,6000,9000]);a.set_xticklabels(['2500','4000','6000','9000']);a.minorticks_off();a.set_yticks([10,20,40]);a.set_yticklabels(['10','20','40']);a.set_xlabel('wavelength (angstrom)');a.set_ylabel('flux density (microjansky)');a.set_title('Colour, corrected for the cycle',loc='left');a.legend(fontsize=7.5,frameon=False)
a=ax[1,1];d=np.geomspace(.5,10,50);k=4*np.pi*(3.0857e21)**2
a.axhspan(4e35,9e36,color='#fde68a',alpha=.7,lw=0);a.text(.53,1.5e36,'accretion in a mass-transferring binary\n(0.5-1.0 + 0.14-0.17 solar masses)',fontsize=7.5,va='center')
a.axhspan(9e33,1.2e34,color='#c7d2fe',lw=0);a.text(.53,1.4e34,'least power that spins up a white dwarf this fast',fontsize=7,bbox=dict(fc='white',ec='none',pad=.6,alpha=.8))
for v,c0,l,ls in ((8.1e-11,'#6b7280','ROSAT limit, 40 eV blackbody','--'),(8.7e-12,'#6b7280','ROSAT limit, 65 eV blackbody','-'),(2.6e-12,'#be123c','ROSAT limit, 20 keV gas (all energies)','-')): a.plot(d,v*k*d**2,color=c0,ls=ls,lw=1.3,label=l)
a.fill_between(d,3.0e32*d**2,1.75e33*d**2,color='#0f766e',alpha=.3,lw=0,label='starlight, 20,000-40,000 K')
a.set_xscale('log');a.set_yscale('log');a.set_ylim(5e31,3e37);a.set_xlim(.5,10);a.set_xticks([.5,1,2,5,10]);a.set_xticklabels(['0.5','1','2','5','10']);a.set_xlabel('distance (kpc)');a.set_ylabel('luminosity (erg/s)');a.set_title('Is there room for accretion power?',loc='left');a.legend(fontsize=7,frameon=False,loc='lower right')
F.savefig('fig.png',dpi=120,bbox_inches='tight')
from PIL import Image
im=Image.open('fig.png').convert('RGB');im.save(sys.argv[2]+'/figure.webp',quality=82,method=6);print(im.size)
