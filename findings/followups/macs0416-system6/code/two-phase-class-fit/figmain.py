from gfit import *
import figc_core as fc, matplotlib.pyplot as plt, re
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8a8984','text.color':'#0b0b0b','axes.labelcolor':'#52514e','xtick.color':'#52514e','ytick.color':'#52514e'})
C={'II':'#257de0','Ia':'#f47230','TDE':'#00a888'};NM={'II':'Type II-P (Nugent)','Ia':'Type Ia (SALT3-NIR)','TDE':'Tidal disruption (grid)'}
MK={'II':'s','Ia':'^','TDE':'D'}
fig=plt.figure(figsize=(11.5,8.2),layout='constrained');sf=fig.subfigures(2,1,height_ratios=[1,1.35])
ax=sf[0].subplots(1,4);fc.draw(ax);sf[0].suptitle('Differences: A and B are clear, nothing significant at C in 2019',x=.01,ha='left',weight='bold')
ax=sf[1].subplots(1,3,width_ratios=[1.15,1.15,1.2]);sf[1].suptitle('One light curve, two phases: best fits and what they predict',x=.01,ha='left',weight='bold')
W={'f140w':1.39,'f150w':1.5,'f210m':2.1,'f300m':2.99,'f444w':4.42}
F=Fit();best={'II':[k for k,m in enumerate(M) if m['name']=='nugent-sn2p'][0]}
e=pd.read_csv('evidence_default.csv')
for c in('Ia','TDE'):best[c]=int(e[e.cls==c].sort_values('lnZ').k.iloc[-1])
for c,k in best.items():
    b=F.best(k);print(c,M[k]['name'],b)
    for a,s in zip(ax,'AB'):
        for ep,ls in((TJ,'-'),(TH,'')):
            q=sorted((W[o[1]],p) for o,p in zip(D,b['pred']) if o[0]==s and o[2]==ep)
            a.plot(*zip(*q),ls=ls,color=C[c],lw=2,marker=MK[c],ms=6 if ls else 8,mfc=C[c] if ls else 'white',mew=1.6,label=NM[c] if ls else None,zorder=2)
for a,s in zip(ax,'AB'):
    for ep,mf,l in((TJ,'#0b0b0b','Webb, 10 Jan 2026'),(TH,'white','Hubble, 2 Sep 2025')):
        o=[x for x in D if x[0]==s and x[2]==ep];a.errorbar([W[x[1]] for x in o],[x[3] for x in o],[np.hypot(x[4],x[5]*x[3]) for x in o],fmt='o',color='#0b0b0b',mfc=mf,ms=8,lw=1.4,zorder=3,label=l)
    a.set_xscale('log');a.set_xticks([1.5,2,3,4.4],['1.5','2','3','4.4']);a.minorticks_off();a.set_ylim(-20,330);a.set_xlabel('Observed wavelength (µm)');a.set_title('Image '+s,loc='left');a.grid(axis='y',color='#e6e5e0',lw=.7);a.set_axisbelow(True)
ax[0].set_ylabel('Flux added (nJy)');ax[1].legend(frameon=False,fontsize=8.5,loc='upper right')
T=pd.read_csv('forecast.csv',index_col=0);a=ax[2];B=['f150w','f200w','f277w','f356w']
for i,c in enumerate(('II','Ia','TDE')):
    for j,b in enumerate(B):
        m,l,h=map(float,re.match(r'(\S+) \((\S+)-(\S+)\)',T.loc[f'2026-12-07 {b} A',c]).groups());x=j+(i-1)*.22
        a.plot([x,x],[l,h],color=C[c],lw=2.4,solid_capstyle='round');a.plot(x,m,MK[c],color=C[c],ms=8,mec='white',mew=1)
a.set_xticks(range(4),[b.upper() for b in B]);a.set_title('A on 7 Dec 2026, predicted (68%)',loc='left');a.set_ylabel('Flux (nJy)');a.grid(axis='y',color='#e6e5e0',lw=.7);a.set_axisbelow(True);a.set_ylim(0,85)
fig.savefig('figure.png',dpi=130)
from PIL import Image
im=Image.open('figure.png').convert('RGB');im.save('figure.webp',quality=82);import os;print(im.size,os.path.getsize('figure.webp'))
