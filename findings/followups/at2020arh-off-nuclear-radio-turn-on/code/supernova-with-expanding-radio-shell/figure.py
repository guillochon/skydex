import sys;sys.argv=['x'];sys.path.insert(0,'scripts');import json,numpy as np,pandas as pd,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
import joint as J,sn
from ssa import shape,slope
plt.rcParams.update({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False})
f,a=plt.subplots(1,3,figsize=(13,4.2));b=json.load(open('raw/joint.json'))['best'];l,m,A,n2,F2,p=b;xp=J.gx[round(round(p/.05)*.05,2)]
def mod(t,nu):
    u=(t-l)/(J.T2-l);n=n2*u**-A;F=F2*u**((m-A)/(9/19));return F*shape(nu/n*xp,p)/shape(xp,p)
K={'3.0':('#1d4ed8','o','VLASS 3 GHz (this work)',3.),'1.66':('#7c3aed','^','ASKAP 1.66 GHz',1.6555),'1.37':('#c2410c','s','ASKAP 1.37 GHz',1.3675),'0.9':('#15803d','D','ASKAP 0.86–0.94 GHz',.9)}
ax=a[0];g=np.linspace(l+.05,2026.3,300)
for k,(c,mk,lab,nu) in K.items():
    q=J.D[abs(J.D[:,1]-nu)<.1];ax.plot(g,mod(g,nu),c=c,lw=1.2);d=q[:,2]>3*q[:,3]
    ax.errorbar(q[d,0],q[d,2],q[d,3],fmt=mk,c=c,ms=5,label=lab);ax.plot(q[~d,0],np.clip(q[~d,2],0,None)+3*q[~d,3],'v',c=c,ms=5,mfc='none')
ax.axvline(J.TO,c='k',lw=.8);ax.text(J.TO-.08,9,'optical transient',rotation=90,ha='right',va='top',fontsize=8)
ax.set_yscale('log');ax.set_ylim(.08,12);ax.set_xlim(2018.9,2026.4);ax.set_xticks(range(2019,2027));ax.set_xlabel('Year');ax.set_ylabel('Flux density (mJy); open triangles are 3σ limits');ax.set_title('Radio light curve and expanding-source model',loc='left',fontsize=10);ax.legend(fontsize=7.5,loc='lower right',framealpha=.9)
ax=a[1];nu=np.geomspace(.7,12,200)
for t,S,e,al,ea,c,lab in((2021.85,2.18,.16,2.26,.31,'#0e7490','7 Nov 2021: slope +2.3 ± 0.3'),(2024.49,6.72,.31,.83,.23,'#1d4ed8','28 Jun 2024: slope +0.8 ± 0.2')):
    w=np.geomspace(2,4,20)
    ax.fill_between(w,S*np.minimum((w/3)**(al-ea),(w/3)**(al+ea)),S*np.maximum((w/3)**(al-ea),(w/3)**(al+ea)),color=c,alpha=.3,lw=0);ax.plot(w,S*(w/3)**al,c=c,lw=2.5,label=lab);ax.errorbar(3,S,e,fmt='o',c=c);ax.plot(nu,mod(t,nu),c=c,lw=1,ls='--')
ax.plot([],[],'k--',lw=1,label='Model');ax.set_xscale('log');ax.set_yscale('log');ax.set_ylim(.15,15);ax.set_xticks([1,2,3,4,6,10],['1','2','3','4','6','10']);ax.minorticks_off();ax.set_xlabel('Frequency (GHz)');ax.set_ylabel('Flux density (mJy)');ax.set_title('VLASS spectrum within each single date',loc='left',fontsize=10);ax.legend(fontsize=7.5,loc='lower right')
ax=a[2];T=sn.T;t0=58862
import sncosmo
mo=sncosmo.Model(source='snana-2004fe',effects=[sn.dust,sncosmo.F99Dust(3.1)],effect_names=['host','mw'],effect_frames=['rest','obs']);mo.set(z=.06,mwebv=.031,t0=58879.5)
r,ft=sncosmo.fit_lc(T,mo,['t0','amplitude','hostebv'],bounds={'hostebv':(0,.6),'t0':(58868,58895)},guess_z=False,guess_t0=False)
tt=np.linspace(58863,58902,200)
for bnd,c,lab in(('ztfg','#15803d','ZTF g'),('ztfr','#c2410c','ZTF r')):
    q=T[T['band']==bnd];ax.errorbar(q['time'],q['flux'],q['fluxerr'],fmt='o',c=c,ms=4.5,label=lab);y=ft.bandflux(bnd,tt,23.9,'ab');k=y>1;ax.plot(tt[k],y[k],c=c,lw=1.2)
ax.plot([],[],'k-',lw=1.2,label='Type Ic SN 2004fe, scaled')
for t,y,s in((58873.4,92,'8,600 K'),(58888.7,120,'5,400 K'),(58895.6,82,'4,600 K')):ax.text(t,y,s,ha='center',fontsize=8,color='.25')
ax.set_xlim(58844,58902);ax.set_ylim(-22,195);ax.axhline(0,c='.7',lw=.7);ax.set_xlabel('MJD (January–February 2020)');ax.set_ylabel('Difference flux (µJy)');ax.set_title('Optical flash, with blackbody temperatures',loc='left',fontsize=10);ax.legend(fontsize=7.5,loc='upper left')
f.tight_layout();f.savefig('raw/figure.png',dpi=130)
from PIL import Image;Image.open('raw/figure.png').convert('RGB').save('raw/figure.webp',quality=86);import os;print(os.path.getsize('raw/figure.webp'),r.chisq)
