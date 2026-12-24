import numpy as np,json,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9.5,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':10.5,'axes.titleweight':'bold','axes.titlelocation':'left'})
f,ax=plt.subplots(2,2,figsize=(11,8.2));b,o,g='#2a63c8','#d9662b','#666666'
# a masses
a=ax[0,0];rows=[('WDJ0600: hydrogen',1.490,.034,b),('WDJ0600: pure helium',1.427,.035,b),('WDJ0600: helium with traces',1.351,.045,b),('WDJ0209: this fit',1.282,.031,o),('WDJ0209: published spectrum',1.338,.022,o)]
for i,(l,m,s,c) in enumerate(rows):a.errorbar(m,-i,xerr=s,fmt='o',c=c,capsize=3,ms=7);a.text(1.105,-i,l,va='center',color=c)
a.axvline(1.37,c=g,ls='--');a.text(1.372,.55,'heaviest white dwarf',color=g,fontsize=8.5);a.set(xlim=(1.1,1.56),ylim=(-4.6,.9),yticks=[],xlabel='companion mass if dark (Suns)',title='a  Companion mass by type of visible star')
a.spines['left'].set_visible(False)
# b min cooling age
a=ax[0,1];J=np.array(json.load(open('companion_grid.json'))['BH0.03']);M=[1.25,1.29,1.31,1.33,1.35,1.369];t=[]
for m in M:
    q=J[abs(J[:,0]-m)<1e-6];k=q[q[:,2]<4];h=k[k[:,1].argmax()];t.append(h[6])
a.fill_between(M,t,6,color=o,alpha=.18);a.plot(M,t,'o-',c=o);a.text(1.312,4.0,'hidden white dwarf\nis faint enough',color='#a8481a');a.text(1.253,.33 +1.2,'would be seen',color=g)
a.axhspan(.67,1.93,color=b,alpha=.18);a.text(1.2525,.80,"system's age, 68% range",color=b)
a.set(ylim=(0,5.4),xlim=(1.248,1.372),xlabel='mass of a white-dwarf companion (Suns)',ylabel='time since it formed (billion years)',title='b  WDJ0209+3804: how old must it be to hide?')
# c spectra
a=ax[1,0];wl=np.arange(380,921,4.);import pandas as pd,os
c=pd.read_csv('ctl.csv',dtype={'GaiaEDR3':str});c=c[[os.path.exists(f'ctl/{s}.npy') for s in c.GaiaEDR3]]
nm=lambda y:y*wl/np.mean((y*wl)[(wl>540)&(wl<740)])
for cl,col,l in(('DA',b,'hydrogen lines (DA)'),('DC','#222222','no lines (DC)'),('DQ',o,'carbon (DQ)')):
    s=np.array([nm(np.load(f'ctl/{x}.npy')[0]) for x in c.GaiaEDR3[c.specClass==cl]])
    if len(s)>4:a.plot(wl,np.median(s,0)+{'DA':.5,'DC':.0,'DQ':-.45}[cl],c=col,lw=1.8);a.text(925,np.median(s,0)[-4:].mean()+{'DA':.5,'DC':0,'DQ':-.45}[cl]+.02,f'{l}, {len(s)}',color=col,fontsize=8.5)
A=np.load('raw/A_MEAN_SPECTRUM_XP.npy');y=nm(A[0]);e=A[1]*wl/np.mean((A[0]*wl)[(wl>540)&(wl<740)])
for k in(.5,0,-.45):a.fill_between(wl,y+k-e,y+k+e,color='k',alpha=.13,lw=0)
a.axvline(656.3,c=g,lw=.7,ls=':');a.axvline(486.1,c=g,lw=.7,ls=':');a.set(xlim=(390,1130),ylim=(-.35,2.0),yticks=[],xticks=[400,500,600,700,800,900],xlabel='wavelength (nm)',ylabel='brightness, offset',title='c  WDJ0600-2930 (grey) against known types')
# d ecc
a=ax[1,1];P=[('J1640+2224',175.46,7.97e-4,.00316),('J1932+1500',198.93,.0289,1.864),('J1822-0848',286.83,.05896,.835),('J1803-2712',406.78,5.07e-4,.334),('J2208+4610',412.49,.03285,.6425),('J2038+3447',461.36,8.17e-4,.160),('J0214+5222',512.04,5.33e-3,.0246),('J0032+6946',527.62,5.32e-4,.0368),('J2016+1948',635.02,1.48e-3,.0649),('J0407+1607',669.07,9.37e-4,.0257),('J2204+2700',815.25,1.52e-3,.0847),('J1711-4322',922.47,2.38e-3,.1026),('J1840-0643',944.64,2.15e-3,.0356),('J0823+0159',1232.4,.01187,.865)]
for lo,hi,col,l in((0,.5,b,'pulsars spinning faster than 0.5 s'),(.5,9,'#222222','pulsars slower than 0.5 s')):
    q=[p for p in P if lo<=p[3]<hi];a.plot([p[1] for p in q],[p[2] for p in q],'o',c=col,ms=6);a.text(178,{b:2.4e-4,'#222222':.105}[col],l,color=col,fontsize=8.8)
for n,p,e,s,dy in(('WDJ0600',921.8,.0523,.0091,1.3),('WDJ0209',274.2,.0292,.0126,.55)):a.errorbar(p,e,yerr=s,fmt='*',c=o,ms=15,capsize=3);a.text(p*1.06,e*dy,n,color=o,fontweight='bold')
a.set(xscale='log',yscale='log',xlim=(160,1500),ylim=(2e-4,.2),xlabel='orbital period (days)',ylabel='eccentricity',title='d  Orbits of pulsars with white dwarfs');a.set_xticks([200,500,1000],['200','500','1000']);a.minorticks_off()
plt.tight_layout();plt.savefig('fig.png',dpi=130)
from PIL import Image;im=Image.open('fig.png').convert('RGB');im.save('figure.webp',quality=82)
