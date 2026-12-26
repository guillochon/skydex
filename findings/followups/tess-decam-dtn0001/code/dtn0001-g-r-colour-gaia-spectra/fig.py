import numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from calib import *;from final import match
from scipy.stats import norm
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
B,O,K,GY='#2a78d6','#d9541e','#222222','#8a8a86'
fig=plt.figure(figsize=(9.2,6.6));gs=fig.add_gridspec(2,12,height_ratios=[1,1.25],hspace=.12,wspace=2.2)
for i,(f,t) in enumerate((('g18','g, 2018-08-04 23:58'),('r18','r, 2018-08-04 23:59'),('Y18','Y, 2018-08-01 23:31'),('BLr','same place as r, 2019-04-29'))):
    a=fig.add_subplot(gs[0,3*i:3*i+3]);d=np.load(f'stamp_{f}.npz');s=float(d['rms']);a.imshow(d['d'],origin='lower',cmap='gray_r',vmin=-2*s,vmax=14*s,extent=[-10.6,10.6]*2)
    a.add_patch(plt.Circle((0,0),1.7,fill=False,ec=O,lw=1.5));a.set_title(t,fontsize=8.5);a.set_xticks([-10,0,10]);a.set_yticks([-10,0,10]);a.tick_params(labelsize=7)
    a.set_xlabel('arcsec',fontsize=8,labelpad=1)
a=fig.add_subplot(gs[1,:6]);v=cat('f18');off=0
for f,b,c,z0,mk in(('g18','g',B,29.551,'o'),('r18','r',O,28.522,'s')):
    p,ix=match(f,v);q=(ix>=0)&(np.array(p['G'])<17)&(np.array(p['G'])>15)&(np.array(p['peak'])<3e4);p=p[q];w=v[ix[q]];y=np.array(w[b])+2.5*np.log10(np.array(p['ap06']))-z0;x=np.array(w['g']-w['r'])
    P,m,r,sd=rclip(np.c_[np.ones(len(x)),x-.826],y,np.ones(len(x)));a.plot(x[m],y[m]+off,mk,ms=3.2,color=c,mec='w',mew=.3);xx=np.array([.45,1.95]);a.plot(xx,P[0]+P[1]*(xx-.826)+off,color=c,lw=1.5);a.text(1.97,P[0]+P[1]*(1.95-.826)+off,b,color=c,va='center',fontweight='bold');off-=.15
a.axvline(.835,color=K,lw=1,ls=':');a.text(.85,.095,'DTN0001',fontsize=8);a.set_ylim(-.22,.12);a.set_xlim(.4,2.03);a.set_xlabel('star g − r from Gaia spectra (mag)');a.set_ylabel('zero point − constant (mag)');a.set_title('Field-star zero points (r shifted by −0.15)',fontsize=9,loc='left')
a=fig.add_subplot(gs[1,6:]);x=np.linspace(-.35,1.3,700)
for m,V,c,l in((.609,.00434,B,'NIR-bright\n(neutral to\nmoderately red)'),(.902,.00674,O,'NIR-faint\n(red)')):
    y=norm.pdf(x,m,V**.5);a.fill_between(x,y,color=c,alpha=.18,lw=0);a.plot(x,y,color=c,lw=1.6);a.text(m-.09 if m<.7 else m+.11,y.max()*.86,l,color=c,ha='right' if m<.7 else 'left',va='center',fontsize=8)
a.axvspan(.835-.046,.835+.046,color=K,alpha=.18,lw=0);a.axvline(.835,color=K,lw=1.5);a.text(.835,7.05,'0.835 ± 0.046',ha='center',fontsize=8.5)
a.plot([-.24],[.35],'x',color=GY,ms=8,mew=2);a.text(-.24,.7,'raw −0.24\n(entry)',color=GY,ha='center',fontsize=8);a.set_ylim(0,7);a.set_yticks([]);a.spines['left'].set_visible(False);a.set_xlabel('DECam g − r (mag)');a.set_title('Compared with the two DES colour groups',fontsize=9,loc='left',pad=14)
fig.savefig('dtn0001-colour.png',dpi=125,bbox_inches='tight')
from PIL import Image;Image.open('dtn0001-colour.png').convert('RGB').save('dtn0001-colour.webp',quality=82)
