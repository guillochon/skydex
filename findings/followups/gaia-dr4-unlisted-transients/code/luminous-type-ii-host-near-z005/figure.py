# Draws the figure from the tables in this folder. Usage: python figure.py out.webp
import csv,os,sys,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as p
H=os.path.dirname(os.path.abspath(__file__));T=lambda n:list(csv.DictReader(open(os.path.join(H,n))))
F=lambda R,k:np.array([float(r[k]) for r in R])
BL,OR,GR,INK='#2a78d6','#eb6834','#8a8983','#0b0b0b'
p.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#898781','text.color':INK,'axes.titlesize':11,'axes.titlelocation':'left','axes.titleweight':'bold'})
f,ax=p.subplots(2,2,figsize=(12,8.4));a,b,c,d=ax.flat
R=[r for r in T('host_spectrum.csv') if r['used']=='1'];l,y,e=F(R,'wavelength_um'),F(R,'flux_uJy'),F(R,'err_uJy')
q=l<4.2
for x in np.arange(.75,4.2,.06):
    k=abs(l-x)<.03
    if k.sum()>1:w=e[k]**-2;a.errorbar(x,(w*y[k]).sum()/w.sum(),w.sum()**-.5,fmt='o',c=INK,ms=3.5,lw=1)
a.plot(l[q],F(R,'model_z0.048_uJy')[q],c=BL,lw=2,label='best galaxy model, z = 0.048');a.plot(l[q],F(R,'model_z0.171_uJy')[q],c=OR,lw=2,ls='--',label='best model at z = 0.171 (Δχ² = 148 worse)')
a.set(title='Host galaxy, SPHEREx',xlabel='Observed wavelength (µm)',ylabel='Flux density (µJy)',ylim=(0,1250));a.legend(frameon=False,fontsize=9,loc='upper right')
R=T('redshift_curves.csv')
for s,co,ls,t in(('host SPHEREx + Legacy Surveys',BL,'-','host galaxy (SPHEREx + optical)'),('transient Gaia spectra',OR,'--','the transient itself (Gaia BP/RP)')):
    r=[x for x in R if x['source']==s];b.plot(F(r,'z'),F(r,'delta_chi2'),c=co,lw=2,ls=ls,label=t)
b.axvline(.1722,c=GR,lw=1.2,ls=':');b.text(.174,98,'1998 redshift\n0.172',fontsize=9,va='top');b.axhline(9,c=GR,lw=.8);b.text(.236,10.5,'Δχ² = 9',fontsize=8.5,ha='right')
b.set(title='Two independent redshift tests',xlabel='Redshift',ylabel='Δχ² (0 = best)',xlim=(0,.24),ylim=(0,100));b.text(.11,72,'host galaxy\n(SPHEREx + optical)',ha='right',fontsize=9.5);b.text(.178,47,'the transient itself\n(Gaia BP/RP)',fontsize=9.5)
R=T('gaia_controls.csv');z,zf=F(R,'z_true'),F(R,'z_fit');c.plot([0,.15],[0,.15],c=GR,lw=1);II=np.array([r['bts_type']!='SN Ia' for r in R])
c.plot(z[II],zf[II],'o',c=BL,ms=6,mec='w',mew=.8,label='type II, IIn or SLSN-II');c.plot(z[~II],zf[~II],'s',c=OR,ms=6,mec='w',mew=.8,label='type Ia')
for r in R:
    if float(r['z_fit'])>.1:c.annotate(r['name'],(float(r['z_true']),float(r['z_fit'])),xytext=(7,-3),textcoords='offset points',fontsize=8.5)
c.set(title=f'Gaia test on {len(R)} known supernovae',xlabel='Catalogued redshift',ylabel='Redshift from Gaia spectra',xlim=(0,.07),ylim=(0,.155));c.legend(frameon=False,fontsize=9,loc='center right')
R=T('wise_lc.csv')
for n,co,m,t in(('1',BL,'o','W1 (3.4 µm)'),('2',OR,'s','W2 (4.6 µm)')):
    r=[x for x in R if x['band']==n and float(x['mjd'])>56000];yr=2000+(F(r,'mjd')-51544.5)/365.25;d.errorbar(yr+(.04 if n=='2' else 0),F(r,'flux_uJy'),F(r,'err_uJy'),fmt=m,c=co,ms=5.5,lw=1.2,mec='w',mew=.6,label=t)
d.axhline(0,c=GR,lw=.8);d.axvline(2015.92,c=GR,lw=1.2,ls=':');d.text(2015.98,176,'Gaia discovery',fontsize=9)
d.set(title='Infrared afterglow, WISE difference fluxes',xlabel='Year',ylabel='Flux density (µJy)',ylim=(-50,185));d.legend(frameon=False,fontsize=9,loc='upper right')
p.tight_layout(h_pad=2,w_pad=2);p.savefig(sys.argv[1],dpi=105)
