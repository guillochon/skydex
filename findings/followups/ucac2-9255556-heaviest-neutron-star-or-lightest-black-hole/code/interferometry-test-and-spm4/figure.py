"""Step 5. Figure."""
import json,sys,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
C=np.genfromtxt('cloud.csv',delimiter=',',names=True);K=json.load(open('kband_odds.json'));plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
f,a=plt.subplots(1,3,figsize=(15,4.9),gridspec_kw=dict(width_ratios=[1.05,1.1,1.05]))
s=a[0].scatter(C['E_mas'],C['N_mas'],c=C['P_yr'],s=9,cmap='viridis',norm=matplotlib.colors.LogNorm(18,150));a[0].plot(0,0,'*',ms=17,color='#d55e00');a[0].annotate('giant',(0,0),(-.6,1.3),ha='right')
for r in(5,10,15,20):a[0].add_patch(plt.Circle((0,0),r,fill=False,color='.8',lw=.7,zorder=0));a[0].text(-r*.866,-r*.5-.3,f'{r}',color='.5',fontsize=8,ha='center',va='top')
a[0].set(xlim=(2.5,-24),ylim=(-12,12),aspect='equal',xlabel='East offset (mas)',ylabel='North offset (mas)',title='Predicted companion position, 2027.25');c=f.colorbar(s,ax=a[0],label='Orbital period (yr)',fraction=.045,pad=.02,ticks=[20,30,50,100,150]);c.ax.set_yticklabels(['20','30','50','100','150']);c.ax.minorticks_off()
b=np.arange(3,8.01,.1);col={'two stars':'#0072b2','three stars':'#009e73','white dwarf(s) + star(s)':'#e69f00'}
for n,k in col.items():a[1].step(b[:-1],np.array(K['nominal']['classes'][n]['hist'])*100,where='post',color=k,lw=2,label=n)
a[1].axvline(6.8,ymax=.68,color='k',ls='--',lw=1.2);a[1].text(6.75,a[1].get_ylim()[1]*.6,'GRAVITY limit reached\non Gaia BH3 (K = 9.1)',ha='right',fontsize=9);a[1].legend(frameon=False,loc='upper right',fontsize=9);a[1].set(xlabel='Companion fainter than giant in K (mag)',ylabel='Share of all odds per 0.1 mag (%)',title='How faint a stellar companion would be',xlim=(3,7.5),ylim=(0,None))
cl=['single NS/BH','white dwarfs only','white dwarf(s) + star(s)','three stars','two stars'];sh=[('nominal','now'),('nominal','null'),('calib','now'),('calib','null')];cc=['#222222','#999999','#e69f00','#009e73','#0072b2']
for i,(m,w) in enumerate(sh):
    q=K[m]['classes'];l=0
    for n,k in zip(cl,cc):
        v=100*(q[n]['now'] if w=='now' else q[n]['after_null']['6.8']);a[2].barh(3-i,v,left=l,color=k,edgecolor='w',lw=1.2,height=.62,label=n if i==0 else None)
        if v>7:a[2].text(l+v/2,3-i,f'{v:.0f}',ha='center',va='center',color='k' if k in('#999999','#e69f00') else 'w',fontsize=9)
        l+=v
    a[2].barh(3-i,100-l,left=l,color='.88',edgecolor='w',height=.62,label='NS/BH + star or white dwarf' if i==0 else None)
a[2].set_yticks([3,2,1,0],['Low NS rate,\nnow','Low NS rate,\nif nothing seen','Higher NS rate,\nnow','Higher NS rate,\nif nothing seen']);a[2].set(xlabel='Odds (%)',title='Odds now and after a blank result',xlim=(0,100));a[2].legend(frameon=False,ncol=2,fontsize=8,loc='upper center',bbox_to_anchor=(.42,-.13))
plt.tight_layout();plt.savefig(sys.argv[1],dpi=95)
