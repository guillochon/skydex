import numpy as np,pandas as pd,json,sys,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from atlas6 import load,bins
C1,C2,C3=sys.argv[1:4];INK,GR='#191919','#666666'
plt.rcParams.update({'font.size':8.5,'axes.edgecolor':'#bbbbbb','axes.labelcolor':INK,'xtick.color':GR,'ytick.color':GR,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':9.5})
yr=lambda m:(m-51544.5)/365.25+2000
fig,ax=plt.subplots(3,2,figsize=(9.6,8.4),sharex=True)
E=lambda a,x,y,e,c,m,l,**k:a.errorbar(x,y,e,fmt=m,ms=5,color=c,mec='white',mew=.6,elinewidth=1,label=l,**k)
for j,n in enumerate(('J0006','J0738')):
    a=ax[0,j]
    for b,c,m,u in((1,C1,'o',10.25),(2,C2,'s',17.34)):
        d=pd.read_csv(f'wise/{n}_forced_w{b}.csv');d=d[(d.n>2)&d.d.notna()];E(a,d.yr,d.d*u,np.hypot(d.e,d.ectl)*u*.8,c,m,f'W{b} ({3.4 if b==1 else 4.6} µm)')
    a.axhline(0,color='#bbbbbb',lw=.8,zorder=0);a.set_ylabel('Infrared change (µJy)');a.legend(frameon=False,loc='upper left')
ax[0,0].set_title('VLASS J0006−3322: infrared step, no optical flare',loc='left',weight='bold');ax[0,1].set_title('VLASS J0738+3628: optical, then infrared, then radio',loc='left',weight='bold')
a=ax[1,0];d=load('atlas/J0006.txt');s=bins(d,60)
for F,c,m in(('o',C1,'o'),('c',C2,'s')):
    q=s[(s.F==F)&(s.e<8)];md=np.average(q.f,weights=q.e**-2.);E(a,yr(q.mjd),q.f-md,q.e,c,m,f'ATLAS {F}')
a.set_ylim(-20,32);a.axhline(0,color='#bbbbbb',lw=.8,zorder=0);a.legend(frameon=False,loc='upper left');a.set_ylabel('Optical change (µJy)')
a=ax[1,1];z=pd.read_csv('zcut/zimg_out.csv');z=z[(z.aperture_arcsec==3)&(z.year>2018.5)];zr=z[z['filter']=='zr'];z=z[z['filter']=='zg']
g=pd.read_csv('raw/gep_J0738.csv');g=g[g.g_flux_error<20];gy=yr(g.g_obs_time.values) if g.g_obs_time.max()>50000 else (2010+g.g_obs_time/365.25 if g.g_obs_time.max()<9000 else 2000+(g.g_obs_time-2451545)/365.25)
k=3631e6*10**(-.4*25.80);b=np.median(g.g_flux[gy<2016]);E(a,gy,(g.g_flux-b)*k,g.g_flux_error*k,C2,'s','Gaia DR4 G, nucleus')
E(a,z.year,z.excess_uJy,z.err_uJy,C1,'o','ZTF g images, 3″ aperture');E(a,zr.year,zr.excess_uJy,zr.err_uJy,C3,'^','ZTF r images, 3″ aperture');a.plot(zr.year,zr.control_median_uJy,'x',color='#888888',ms=5,label='Control galaxies, r');a.axhline(0,color='#bbbbbb',lw=.8,zorder=0);a.set_ylim(-6,32);a.legend(frameon=False,loc='upper right');a.set_ylabel('Optical change (µJy)')
print('Gaia uJy per e/s',k,list(zip(np.round(gy,2),np.round((g.g_flux-b)*k,1))))
a=ax[2,0];v=json.load(open('raw/vast.json'))
E(a,[2019.523,2022.142,2024.735],[.23,2.81,3.54],[.14,.15,.15],C1,'o','3 GHz (VLASS)');E(a,[2022.065],[1.36],[.215],C2,'D','1.66 GHz (RACS)')
import re
X=[];Y=[];S=[];LX=[2022.33];LY=[.81]
for n,t,q in v['R']:
    if n=='J0006' and isinstance(q,list) and q:
        q=np.array(q);T=yr(v['D']['ASKAP-'+re.search(r'sb(\d+)',t)[1]]);s=np.hypot((q[:,0]-1.515926)*.835,q[:,1]+33.367931)*3600;i=s.argmin();rm=np.median(q[s<900,8]) if (s<900).any() else .21
        if s[i]<8:X.append(T);Y.append(q[i,2]);S.append(rm)
        else:LX.append(T);LY.append(5*rm)
E(a,X,Y,S,C3,'^','0.89 GHz (VAST)');a.plot(LX,LY,'v',mfc='none',mec=C3,ms=5,label='0.89 GHz, 5σ limits')
a.set_ylim(0,6.2);a.set_ylabel('Radio flux density (mJy)');a.legend(frameon=False,loc='upper left')
a=ax[2,1];E(a,[2019.318,2021.863,2024.555],[2.10,5.50,2.86],[.14,.14,.16],C1,'o','3 GHz (VLASS)');E(a,[2016.5],[.45],[.07],'#b87e00','p','0.144 GHz (LoTSS, 2015–2019)');E(a,[2022.285],[1.28],[.22],C3,'^','0.89 GHz (RACS)');a.axvline(2021.81,color=GR,lw=.8,ls=':');a.text(2021.7,.25,'DESI spectrum',ha='right',fontsize=8,color=GR);a.set_ylim(0,6.2);a.legend(frameon=False,loc='upper left');a.set_ylabel('Radio flux density (mJy)')
for a in ax.flat:a.set_xlim(2014,2026.9);a.grid(axis='y',color='#eeeeee',lw=.7);a.set_axisbelow(True)
for a in ax[2]:a.set_xlabel('Year')
plt.tight_layout();plt.savefig('img/fig.png',dpi=115)
from PIL import Image;im=Image.open('img/fig.png').convert('RGB');im.save('img/figure.webp',quality=84);import os;print(im.size,os.path.getsize('img/figure.webp'))
