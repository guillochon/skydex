"""Both figures, from summary.json, curves.csv, samples.csv, radio.json, bbody.json and phot.csv."""
import csv,json,os,sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
H=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); A=sys.argv[1] if len(sys.argv)>1 else H+'/out'
S=json.load(open(H+'/out/summary.json')); C={}
for r in csv.DictReader(open(H+'/out/curves.csv')): C.setdefault((r['model'],r['band']),[]).append([float(r[x]) for x in ('mjd','p16','p50','p84')])
RAD=json.load(open(H+'/out/radio.json')); BB=json.load(open(H+'/out/bbody.json'))
INK,SUB,GRID='#1f2328','#59636e','#e4e7eb'; BLUE,OR,AQ,YE,MG='#257de0','#f47230','#00b894','#f2a600','#ee7fac'
plt.rcParams.update({'font.size':9,'axes.edgecolor':'#b8bfc7','axes.linewidth':.7,'text.color':INK,'axes.labelcolor':INK,'xtick.color':SUB,'ytick.color':SUB,'axes.spines.top':False,'axes.spines.right':False,'font.family':'DejaVu Sans'})
D=[(float(r['mjd']),r['band'],float(r['flux']),float(r['err'])) for r in csv.DictReader(open(H+'/data/phot.csv'))]
M=[('ni','Nickel supernova'),('magnetar','Magnetar'),('csm_wind','Shock in a dense wind'),('csm_shell','Shock in a dense shell'),('tde','Tidal disruption (MOSFiT)')]
B=[('zg',BLUE,'o','-','ZTF g'),('zr',OR,'o','-','ZTF r'),('ac',BLUE,'s','--','ATLAS c'),('ao',OR,'s','--','ATLAS o')]
fig,ax=plt.subplots(2,3,figsize=(11,6.6)); 
for a,(k,lab) in zip(ax.flat,M):
    for i,(b,c,mk,ls,bl) in enumerate(B):
        T,*q=np.array(C[k,b]).T; T=T-59271; a.fill_between(T,q[0],q[2],color=c,alpha=.16,lw=0); a.plot(T,q[1],ls,color=c,lw=1.6)
        d=np.array([(t-59271,f,e) for t,x,f,e in D if x==b and 59262<t<59350]); a.errorbar(d[:,0],d[:,1],d[:,2],fmt=mk,ms=4,color=c,mfc=c if mk=='o' else 'white',mew=1,elinewidth=.7,lw=0,label=bl,zorder=3)
    a.axhline(0,color=GRID,lw=.8,zorder=0); a.set(xlim=(-9,78),ylim=(-22,118)); a.set_title(lab,loc='left',fontsize=10,weight='bold'); a.text(.98,.93,f"χ² = {S['models'][k]['chi2']:.0f} (121 points)",transform=a.transAxes,ha='right',color=SUB)
for a in ax[:,0]: a.set_ylabel('Flux density (µJy)')
for a in (ax[0,2],*ax[1,:2]): a.set_xlabel('Days since 25 February 2021')
ax[0,0].legend(frameon=False,fontsize=8,loc='upper right',bbox_to_anchor=(1,.9),handletextpad=.3)
a=ax[1,2]; a.set_title('Model evidence',loc='left',fontsize=10,weight='bold')
for y,(k,lab) in enumerate(M[::-1]):
    r=S['models'][k]['dlnZ']; a.plot(r,[y+.13]*len(r),'o',color=INK,ms=6,label='Real flare' if y==0 else None)
    s=S['injected']['ni'].get(k); a.plot([s],[y-.17],'D',mfc='white',mec=INK,ms=5.5,label='Simulated nickel supernova' if y==0 else None)
a.set_yticks(range(5),['Tidal\ndisruption','Shell','Wind','Magnetar','Nickel']); a.set_ylim(-.6,5.3); a.axvline(0,color=GRID,lw=.9,zorder=0); a.set_xlabel('ln evidence relative to nickel'); a.legend(frameon=False,fontsize=8,loc='upper left',handletextpad=.3); a.tick_params(axis='y',length=0,labelcolor=INK)
fig.tight_layout(w_pad=1.6,h_pad=1.6); fig.savefig(A+'/model-fits.webp',dpi=130,pil_kwargs=dict(quality=82))
# --- redshift figure
P={}
for r in csv.DictReader(open(H+'/out/samples.csv')): P.setdefault(r['model'],[]).append((float(r['z']),float(r['w_host'])))
fig,ax=plt.subplots(1,2,figsize=(10.5,4.1)); a=ax[0]; g=np.linspace(0,.4,300)
for y,(k,lab) in enumerate((M[:4])[::-1]):
    p=np.array(P[k])
    for w,c,al,n in ((np.ones(len(p)),BLUE,.25,'Flat redshift prior'),(p[:,1],OR,.25,'Volume and host-luminosity prior')):
        x=np.r_[p[:,0],-p[:,0]]; f=gaussian_kde(x,bw_method=.08,weights=np.r_[w,w])(g); f/=f.max()*1.12; a.fill_between(g,y,y+f,color=c,alpha=al,lw=0,label=n if y==0 else None); a.plot(g,y+f,color=c,lw=1.4)
    a.axhline(y,color=GRID,lw=.8,zorder=0)
a.set_yticks([.35+i for i in range(4)],['Shell','Wind','Magnetar','Nickel']); a.tick_params(axis='y',length=0,labelcolor=INK); a.set(xlim=(0,.4),ylim=(0,4.75),xlabel='Redshift'); a.set_title('Redshift allowed by each model',loc='left',fontsize=10,weight='bold'); a.legend(frameon=False,fontsize=8,loc='upper right',ncol=2,columnspacing=1,handlelength=1.4)
a=ax[1]; zb=[.05,.1,.15,.2,.3]; e=BB['59290.5']['z']; v=np.array([e[str(z)]['v'] for z in zb])/2.998e5
a.fill_between(zb,v[:,1],v[:,2],color=BLUE,alpha=.25,lw=0); a.plot(zb,v[:,0],'-o',color=BLUE,ms=5,lw=2); t=[r for r in RAD['table'] if .02<=r['z']<=.3]; a.plot([r['z'] for r in t],[r['SB82358']['beta_mean'] for r in t],'-s',color=OR,ms=5,lw=2)
a.text(.185,.47,'Radio source, 2021 to 2026\n(self-absorption)',ha='right',color=INK); a.text(.305,.112,'Optical photosphere, first 20 days',ha='right',color=INK)
a.axhspan(10000/2.998e5,30000/2.998e5,color='#8b949e',alpha=.18,lw=0); a.text(.305,.05,'Typical stripped-envelope supernovae',ha='right',fontsize=8,color=SUB)
a.set(xlim=(0,.31),ylim=(0,.72),xlabel='Redshift',ylabel='Average speed / speed of light'); a.set_title('Speeds implied by the measurements',loc='left',fontsize=10,weight='bold')
fig.tight_layout(w_pad=2.5); fig.savefig(A+'/redshift-and-speed.webp',dpi=130,pil_kwargs=dict(quality=85))
