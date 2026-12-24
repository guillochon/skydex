import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt,json
from orbit import *;from j2 import ground
B,O,A='#257de0','#f47230','#00b894';INK,MUT='#0b0b0b','#52514e'
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.edgecolor':'#c3c2b7','axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':MUT,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False})
G=pd.read_csv('ground_final.csv');U='PS1,VST2013,VIKING,KIDS,c4d'.split(',')
F=Fit('gaia_epochs.csv',jit=.05,scale=1.471,ground=ground(U,8,G));F0=Fit('gaia_epochs.csv',jit=.05,scale=1.471);r=np.random.default_rng(0)
c=np.load('post_all.npy');c=c[r.choice(len(c),1500)];c0=np.vstack([np.load('post_gaia1.npy'),np.load('post_gaia2.npy')]);c0=c0[r.choice(len(c0),3000)]
line=np.array([-.3,.42,-105.5,-1.06]);px=11.03;t=np.linspace(2009.8,2030,240)
def red(x,y,t):fa,fd=pfac(t);d=t-2017.5;return x-px*fa-line[0]-line[2]*d,y-px*fd-line[1]-line[3]*d
fig,ax=plt.subplots(1,3,figsize=(10.4,3.9),gridspec_kw=dict(width_ratios=[1.25,1.25,1]))
P=red(*F.predict(c,t,r),t);Q=red(*F0.predict(c0,t,r),t)
ob=red(G.x.values,G.y.values,G.t.values);lab={'PS1':('Pan-STARRS1','o',MUT),'VST2013':('VST ATLAS','s',O),'c4d':('DECam','D',O)}
for k,a in enumerate(ax[:2]):
    a.fill_between(t,*np.percentile(Q[k],[2.5,97.5],axis=0),color='#e1e0d9',lw=0,label='Gaia only, 95%');a.fill_between(t,*np.percentile(P[k],[2.5,97.5],axis=0),color=B,alpha=.35,lw=0);a.plot(t,np.median(P[k],axis=0),color=B,lw=1.8,label='orbit, all data');a.axhline(0,color=MUT,lw=.8,ls=(0,(4,3)))
    a.axvspan(2014.86,2020.05,color='#257de0',alpha=.07,lw=0)
    for s,q in G.groupby('survey'):
        i=q.index;n,m,col=lab.get(s,('KiDS, VIKING','^',A));e=np.hypot(q[['ex','ey'][k]],8);a.errorbar(q.t,ob[k][i],e,fmt=m,ms=5.5,color=col,mec='white',mew=.7,elinewidth=1,label=n if s!='VIKING' else None,zorder=5)
    a.set_ylabel(['East','North'][k]+' offset from Gaia straight line (mas)');a.set_xlabel('Year');a.grid(axis='y',color='#efeee8',lw=.7);a.set_axisbelow(True)
ax[0].set_ylim(-330,250);ax[1].set_ylim(-420,200);ax[0].text(2017.45,-315,'Gaia DR4',ha='center',color=MUT,fontsize=8);fig.legend(*ax[0].get_legend_handles_labels(),frameon=False,fontsize=8,loc='upper left',ncol=6,bbox_to_anchor=(.05,1.0))
a=ax[2]
for f,n,col,ls in(('all','all data',B,'-'),('ps1free','Pan-STARRS1 frame free',O,'-'),('nops1','no Pan-STARRS1',A,'-')):
    p=json.load(open(f'r_{f}.json'));z=p['prof_M2'];m=np.array([float(k) for k in z]);v=np.array(list(z.values()))/max(1,p['chi2']/p['dof']);v-=v.min();a.plot(m,v,color=col,lw=2,label=n)
a.axhline(9,color=MUT,lw=.8,ls=(0,(4,3)));a.text(4.9,9.4,'3σ',color=MUT,ha='right');a.axvspan(1.2,1.38,color='#e1e0d9',lw=0,zorder=0);pass;a.set_xlim(.75,5);a.set_ylim(0,24);a.set_xlabel('Companion mass (solar masses, dark)');a.set_ylabel('Δχ², scaled to fit quality');a.legend(frameon=False,fontsize=7,labelspacing=.2,loc='lower right',bbox_to_anchor=(1.04,-.02))
fig.tight_layout(rect=(0,0,1,.93));fig.savefig('fig.png',dpi=125)
from orbit import RA0
m=np.median(P[1],axis=0);json.dump(dict(curve=[[round(float(a),2),round(float(b),1)] for a,b in zip(t[::6],m[::6])],obs={s:[[round(q.t,3),round(float(ob[1][i]),1),round(float(np.hypot(q.ey,8)),1)] for i,q in g.iterrows()] for s,g in G.groupby('survey')}),open('plot.json','w'))
