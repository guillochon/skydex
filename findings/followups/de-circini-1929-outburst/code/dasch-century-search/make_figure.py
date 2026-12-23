"""Figure for the follow-up: 1929 image sequence, both light curves, and eruption recovery by year. Writes fig.png."""
import json,glob,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as p
from astropy.io import fits; from scipy.ndimage import gaussian_filter,shift
BLUE,ORG,INK,MUT,GRID='#257de0','#f47230','#0b0b0b','#52514e','#e1e0d9'
p.rcParams.update({'font.size':9,'axes.edgecolor':GRID,'axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':MUT,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False})
res={}
for f in ('all.jsonl',):
    if glob.glob(f):
        for r in map(json.loads,open(f)):
            if r['status']=='ok': res[r['file']]=r
def cut(n,h=33):
    r=res.get(n,dict(tx=417,ty=417)); d=gaussian_filter(np.nan_to_num(fits.getdata(f'sess/cutouts/{n}.fits').astype(float)),.8); tx,ty=int(r['tx']),int(r['ty'])
    d=shift(d[ty-h-3:ty+h+4,tx-h-3:tx+h+4],(-(r['ty']%1),-(r['tx']%1)),order=1)[3:-3,3:-3]; return (d-np.median(d))/(1.48*np.median(abs(d-np.median(d))))
N=lambda k:glob.glob(f'sess/cutouts/*{k}m*')[0].replace('\\','/').split('/')[-1][:-5]
stk=lambda S:np.mean([np.clip(cut(n),-3,10) for n in S],0)*len(S)**.5*.6
tail=[N(k) for k in('mf13124','mf13158','mf13164','mf13168','mf13169','mf13170')]; quiet=sorted(n for n,r in res.items() if '_mf' in n and 26000<r['mjd']<26120 and r['m90']>15.6)[:6]; print('quiet',quiet)
P=[(cut(N('mf12900')),'15 Mar 1929\nnot seen'),(cut(N('rb00213'),160)/2.2,'19 Mar, wider field\nB 10.3 (trailed images)'),(cut(N('mf12956')),'4 Apr\nB 13.7'),(stk(tail),f'15 May–1 Jun\n{len(tail)} plates stacked'),(stk(quiet),f'1930, not seen\n{len(quiet)} plates stacked')]
fig=p.figure(figsize=(9.2,7.0)); gs=fig.add_gridspec(2,1,height_ratios=[1,2.0],hspace=.24,left=.075,right=.98,top=.94,bottom=.07); g0=gs[0].subgridspec(1,5,wspace=.05); g1=gs[1].subgridspec(1,2,wspace=.22,width_ratios=[1.25,1])
for i,(c,t) in enumerate(P):
    a=fig.add_subplot(g0[i]); a.imshow(c,origin='lower',cmap='gray_r',vmin=-1.5,vmax=8); a.set_xticks([]);a.set_yticks([]); a.set_title(t,fontsize=8.5)
    m=(c.shape[0]-1)/2; g,l=(75,30) if i==1 else (5,6)
    for s in (-1,1): a.plot([m+s*g,m+s*(g+l)],[m,m],c=ORG,lw=1.6)
    if i==0: a.plot([4,4+30/1.44],[4,4],c=INK,lw=2); a.text(4,7,'30″',fontsize=8)
    if i==1: a.plot([14,14+120/1.44],[14,14],c=INK,lw=2); a.text(14,26,'120″',fontsize=8)
a=fig.add_subplot(g1[0]); b=json.load(open('tail29_bins.json')); s0=1.12
d29=[(0,10.3,.3),(16.0,13.7,.3),(16.97,13.7,.3),(18.9,14.2,.4),(27.9,14.4,.3)]
a.errorbar([x+s0 for x,_,_ in d29],[y for _,y,_ in d29],[e for *_,e in d29],fmt='o',ms=6,c=BLUE,lw=1.2,label='1929, single nights (B)')
for x in b:
    if x['lo'] in (50,65,80): a.errorbar(x['mean_day']+s0,x['B'],1.0857*x['scatter']/x['excess'],fmt='o',ms=6,c=BLUE,mfc='#fff',lw=1.2,label='1929 tail, this work' if x['lo']==50 else None)
v=np.array([(.98,9.85),(1.99,10.27),(3,10.6),(8.99,12.6),(12.99,13.32)]); a.plot(v[:,0],v[:,1]+.39,'s-',ms=6,lw=1.3,c=ORG,label='2003, CCD V + 0.39'); a.plot([12.99,161.2],[13.71,18.27],'--',lw=1,c=ORG); a.plot(161.2,18.27,'s',ms=6,c=ORG,mfc='#fff',label='17 Mar 2004, CCD B')
a.axhline(18.04,c=MUT,lw=.8,ls=':'); a.text(1.0,18.4,'median B of the counterpart, 2004–2018',fontsize=8,color=MUT,va='center')
a.set_xscale('log'); a.set_xlim(.85,220); a.set_ylim(18.9,9.5); a.set_xticks([1,3,10,30,100]); a.set_xticklabels(['1','3','10','30','100']); a.set_xlabel('days after 9.0 Oct 2003 (1929 shifted to match at B 10.3)'); a.set_ylabel('B magnitude'); a.grid(c=GRID,lw=.6); a.set_axisbelow(True); a.legend(frameon=False,loc='upper right',fontsize=8); a.set_title('The two eruptions fade at a similar rate',loc='left',fontsize=10)
a=fig.add_subplot(g1[1]); r=json.load(open('recur.json')); q=r['2003_by5']; w=r['1929_by5']
a.bar([x+2.5 for x,_ in q],[y*100 for _,y in q],width=4.4,color=BLUE,label='2003 shape'); a.step([x for x,_ in w]+[1990],[y*100 for _,y in w]+[w[-1][1]*100],where='post',c=INK,lw=1.3,label='1929 shape'); a.set_xlim(1888,1992); a.set_ylim(0,115); a.set_yticks([0,20,40,60,80,100]); a.legend(frameon=False,ncol=2,fontsize=8,loc='upper left')
a.set_ylabel('simulated eruptions recovered (%)'); a.set_xlabel('year of eruption'); a.grid(axis='y',c=GRID,lw=.6); a.set_axisbelow(True); a.set_title('Would the plates have caught another?',loc='left',fontsize=10)
fig.savefig('fig.png',dpi=120)
