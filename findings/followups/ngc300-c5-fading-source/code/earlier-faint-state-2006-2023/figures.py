#!/usr/bin/env python3
"""lightcurve.webp and stamps.webp from nightly.json and stamps.json (next to this file)."""
import json,io,os,sys,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from PIL import Image
H=os.path.dirname(os.path.abspath(__file__));out=sys.argv[1] if len(sys.argv)>1 else H;J=json.load(open(H+'/nightly.json'));INK,SUB,B,O='#191919','#666666','#257de0','#d9541e'
plt.rcParams.update({'font.size':10,'text.color':INK,'axes.labelcolor':SUB,'xtick.color':SUB,'ytick.color':SUB,'axes.edgecolor':'#cccccc'})
yr=lambda m:2000+(m-51544.5)/365.25
def sv(f,n):b=io.BytesIO();f.savefig(b,dpi=125,facecolor='white');Image.open(b).convert('RGB').save(f'{out}/{n}.webp',quality=78,method=6)
f,ax=plt.subplots(2,1,figsize=(9,6.8),sharex=True,gridspec_kw=dict(hspace=.24,left=.08,right=.98,top=.93,bottom=.08))
for a,bs,F,t in((ax[0],'iIz',3.82,'Red light (I, i, z), relative to Hubble F814W in 2014'),(ax[1],'r',2.03,'r band, relative to the Hubble r-equivalent in 2014')):
    S=[o for o in J['nights'] if o['band'] in bs and o['single_err']/F<.4];g=[o for o in J['nights'] if o['band'] in bs and o['single_err']/F>=.4]
    a.axhline(0,color='#bbbbbb',lw=1);a.axhline(1,color=O,lw=1,ls=(0,(4,3)))
    a.errorbar([yr(o['mjd']) for o in g],[o['single']/F for o in g],[o['single_err']/F for o in g],fmt='o',ms=4,color='#a9c9ee',elinewidth=1,label='Ground-based, noisy nights',zorder=2) if g else None
    a.errorbar([yr(o['mjd']) for o in S],[o['single']/F for o in S],[o['single_err']/F for o in S],fmt='o',ms=8,color=B,mec='white',mew=1,elinewidth=1.6,label='Ground-based, one point per night',zorder=3)
    a.plot([yr(56838)],[1],'D',ms=10,color=O,mec='white',mew=1,label='Hubble, 2014-06-30',zorder=4);a.set_title(t,loc='left',fontsize=11,color=INK);a.set_ylabel('Flux of c5 / 2014 flux');a.grid(axis='y',color='#eeeeee',lw=.8);a.set_axisbelow(True);a.set_ylim(-.75,1.75)
    for s in('top','right'):a.spines[s].set_visible(False)
ax[0].legend(frameon=False,loc='upper left',bbox_to_anchor=(.1,1.0),fontsize=9);ax[1].set_xlabel('Year');ax[1].set_xticks(range(2006,2025,2));sv(f,'lightcurve')
K=json.load(open(H+'/stamps.json',encoding='utf-8'))
f,ax=plt.subplots(3,len(K),figsize=(2.05*len(K),6.7),gridspec_kw=dict(hspace=.04,wspace=.04,left=.035,right=.995,top=.92,bottom=.01))
for k,m in enumerate(K):
    S,M,P=[np.array(m[q],float) for q in('data','model_c5_at_2014','c5_at_2014')];R=S-M+P;v=P.max();n=1.4826*np.nanmedian(abs(R-np.nanmedian(R)));b=np.nanmedian(M);c=S.shape[0]//2
    for a,q,hi in zip(ax[:,k],(S-b,M-b,R),(2.2,2.2,1.15)):
        a.imshow(q,origin='lower',cmap='gray_r',vmin=-max(.5*v,1.5*n),vmax=max(hi*v,3*n));a.set_xticks([]);a.set_yticks([]);a.add_patch(plt.Circle((c,c),.85/m['scale_arcsec_per_px'],fill=False,color=O,lw=1.5))
    ax[0,k].set_title(m['label'],fontsize=9,color=INK)
for a,t in zip(ax[:,0],('Data','Model, c5 at 2014 level','Data minus other stars')):a.set_ylabel(t,fontsize=9,color=INK)
sv(f,'stamps')
