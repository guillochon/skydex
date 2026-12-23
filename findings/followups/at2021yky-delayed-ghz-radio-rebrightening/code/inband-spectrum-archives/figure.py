import json;import numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from equipartition import peak,shape,z,c,day
T0=59481.9;plt.rcParams.update({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False})
f,a=plt.subplots(1,3,figsize=(13,4.1));ax=a[0]
B,O,G,P='#1d4ed8','#c2410c','#15803d','#7c3aed'
for t,s,e in((58565.73-T0,-.065,.115),(59556.25-T0,.203,.122),(60515.37-T0,4.151,.131)):
    if s>3*e:ax.errorbar(t,s,e,fmt='o',c=B,label='VLASS 3 GHz (this work)')
    else:ax.plot(t,max(s,0)+3*e,'v',c=B)
for t,s,e in((59212.45-T0,.036,.183),(60621.61-T0,1.835,.157)):
    if s>3*e:ax.errorbar(t,s,e,fmt='s',c=O,label='ASKAP 1.37 GHz (entry)')
    else:ax.plot(t,s+3*e,'v',c=O)
ax.errorbar(60302.49-T0,.652,.179,fmt='D',c=G,label='ASKAP 0.94 GHz (entry)')
ax.plot(57700-T0,.18+3*.084,'v',c=P,label='LoTSS 144 MHz limit, 2016 (this work)')
for t in(61058.41-T0,61062.39-T0):ax.axvline(t,c='.6',ls=':',lw=1)
ax.text(61050-T0,.16,'ASKAP 2026, not measured',rotation=90,ha='right',va='bottom',fontsize=8,color='.35')
ax.axvline(0,c='k',lw=.8);ax.text(-25,7.2,'optical peak',rotation=90,ha='right',va='top',fontsize=8)
ax.set_yscale('log');ax.set_ylim(.02,8);ax.set_xlabel('Observer-frame days from optical peak');ax.set_ylabel('Flux density (mJy); triangles are 3σ limits');ax.legend(fontsize=7.5,loc='lower left',framealpha=.9);ax.set_title('Radio light curve',loc='left',fontsize=10)
ax=a[1];nu=np.geomspace(.7,30,300)
rg=np.random.default_rng(3);L=[]
for _ in range(600):
    q=rg.normal(1.59,.25)
    if .2<q<2.45:
        p=rg.uniform(2.3,3.2);S=rg.normal(4.15,.25)
        try:n,F,n1=peak(q,p,3.,S)
        except ValueError:continue
        L.append(S*shape(nu,n1,p)/shape(3.,n1,p))
ax.fill_between(nu,*np.percentile(L,[5,95],axis=0),color=B,alpha=.18,lw=0,label='Homogeneous self-absorbed source (90%)')
w=np.array([2,4.]);ax.plot(w,4.15*(w/3)**1.59,c=B,lw=3,label='VLASS in-band slope, 24 Jul 2024: +1.6 ± 0.25')
ax.errorbar(3,4.15,.13,fmt='o',c=B);ax.errorbar(1.3675,1.835,.157,fmt='s',c=O,label='ASKAP, 106 days later');ax.errorbar(.9435,.652,.179,fmt='D',c=G,label='ASKAP, 213 days earlier')
ax.set_xscale('log');ax.set_yscale('log');ax.set_ylim(.1,30);ax.set_xticks([1,2,3,5,10,20],['1','2','3','5','10','20']);ax.minorticks_off();ax.set_xlabel('Frequency (GHz)');ax.set_ylabel('Flux density (mJy)');ax.legend(fontsize=7.5,loc='upper right');ax.set_title('Spectrum',loc='left',fontsize=10)
ax=a[2];C=[e for e in json.load(open('raw/vctl.json')) if e['iso'] and e['IA']<1.25 and e['sep']>.3 and 'mid' in e]
x=[np.log(e['A']*e['IA']/e['mid'])/np.log(3/1.3675) for e in C];y=[e['alpha'] for e in C];s=[.763/e['A'] for e in C]
ax.plot([-2.5,2.5],[-2.5,2.5],c='.6',lw=1);ax.errorbar(x,y,s,fmt='o',c='.35',ms=4,elinewidth=.8,label=f'{len(C)} compact field sources');ax.errorbar(1.0,1.59,.18,.12,fmt='*',ms=13,c=B,label='AT 2021yky')
ax.set_xlim(-2,2);ax.set_ylim(-2.6,2.2);ax.set_xlabel('Index from ASKAP 1.37 GHz and VLASS 3 GHz');ax.set_ylabel('Index inside the VLASS band (2–4 GHz)');ax.legend(fontsize=7.5,loc='upper left');ax.set_title('Check of the in-band index',loc='left',fontsize=10)
f.tight_layout();f.savefig('raw/figure.png',dpi=130)
from PIL import Image;Image.open('raw/figure.png').convert('RGB').save('raw/figure.webp',quality=88);import os;print(os.path.getsize('raw/figure.webp'))
