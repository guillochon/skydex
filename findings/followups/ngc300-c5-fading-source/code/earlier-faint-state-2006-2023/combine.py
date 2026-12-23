"""Nightly fluxes from frames whose pixels at c5 were observed (DQ mask applied), group averages and constant-star controls."""
import json,glob,os,sys,numpy as np
from astropy.time import Time
from scene_fit import STARS
F814=10**((23.9-STARS[:,2])/2.5);F606=10**((23.9-STARS[:,3])/2.5);NB=(2.9458,.4393);rob=lambda v:1.4826*np.median(abs(v-np.median(v)))
mx=lambda b,i,v:v*0+(i) if b in 'iIz' else (.72*v+.28*i if b=='r' else v)
O=[]
for p in glob.glob('results/[irzIV]_*.json'):
    o=json.load(open(p))
    if o.get('err'):continue
    if o['reg'][2]<12 or o['blank']>3.2:print('drop',o['file'],o['reg'],round(o['blank'],1));continue
    q=np.array(o['pair_ctl']);v=np.array(o['pair']);m=np.median(q,0);s=np.array([z if z is not None else np.nan for z in o['stars']],float)-o['blankmed']
    f8,f6=F814,F606;b=o['band'];base=mx(b,f8,f6);F=o['F2014'];k=np.isfinite(s)&(base>.4*F)&(base<2.5*F)
    O.append(dict(file=o['file'],tel='VST' if 'r2023' in o['file'] else 'DECam' if o['file'][:3]=='c4d' else 'Mosaic-2',band=b,mjd=o['mjd'],exp=o['exp'],fwhm=o['fwhm'],F=F,d1=o['f']-o['blankmed'],e1=o['blank'],dc=v[0]-m[0],ec=rob(q[:,0]),dn=v[1]-m[1],en=rob(q[:,1]),dp=v.sum()-m.sum(),ep=rob(q.sum(1)),stars=s,k=k,star=rob(s[k])))
def comb(L,tag=None):
    c=lambda d,e:(sum(o[d]/o[e]**2 for o in L)/sum(1/o[e]**2 for o in L),sum(1/o[e]**2 for o in L)**-.5)
    b=L[0]['band'];F=L[0]['F'];nb=mx(b,*NB);a,ea=c('d1','e1');j,ej=c('dc','ec');n,en=c('dn','en');p,ep=c('dp','ep')
    w=np.array([1/o['e1']**2 for o in L]);w/=w.sum();S=w@np.array([o['stars'] for o in L]);k=np.all([o['k'] for o in L],0)&np.isfinite(S);s=S[k]-np.median(S[k])
    return dict(tel=L[0]['tel'],band=b,date=Time(np.mean([o['mjd'] for o in L]),format='mjd').iso[:10],mjd=float(np.mean([o['mjd'] for o in L])),n=len(L),F2014=F,single=F+a,single_err=ea,c5=F+j,c5_err=ej,nb=nb+n,nb_err=en,pair=F+nb+p,pair_err=ep,pair2014=F+nb,star_mad=float(rob(s)),nstar=int(k.sum()),nstar_low=int((s<=a).sum()))
G={}
for o in O:G.setdefault((o['tel'],o['band'],Time(o['mjd']-.5,format='mjd').iso[:10]),[]).append(o)
N=sorted((comb(L) for L in G.values()),key=lambda x:x['mjd'])
fmt=lambda x:'%-8s %s %s n%d | single %5.2f+-%.2f | joint c5 %5.2f+-%.2f nb %5.2f+-%.2f | pair %5.2f+-%.2f/%.2f | F2014 %.2f stars MAD %.2f, as low %d/%d'%tuple(x[k] for k in('tel','band','date','n','single','single_err','c5','c5_err','nb','nb_err','pair','pair_err','pair2014','F2014','star_mad','nstar_low','nstar'))
for x in N:print(fmt(x))
g={}
for t,sel in {'2006-07 I/i/z':lambda o:o['mjd']<54500 and o['band'] in 'iIz','2006-07 V':lambda o:o['mjd']<54500 and o['band']=='V','2015-11..2018 i/z':lambda o:57300<o['mjd']<59000 and o['band'] in 'iz','2016 i':lambda o:57600<o['mjd']<57800 and o['band']=='i','2015-11..2016 z':lambda o:57300<o['mjd']<57800 and o['band']=='z'}.items():
    L=[o for o in O if sel(o)];g[t]=comb(L);print('GROUP',t,fmt(g[t]))
for b,a,z in(('r',56950,57251),('z',57002,57344)):
    A,Z=[next(o for o in O if o['band']==b and int(o['mjd'])==m) for m in(a,z)];q=(A['stars']-Z['stars']);k=A['k']&Z['k']&np.isfinite(q);q=q[k]-np.median(q[k])
    for d,e in(('d1','e1'),('dc','ec'),('dp','ep')):print('SAME BAND',b,d,'drop %.2f +- %.2f'%(A[d]-Z[d],np.hypot(A[e],Z[e])))
    g['drop_'+b]=dict(single=A['d1']-Z['d1'],single_err=float(np.hypot(A['e1'],Z['e1'])),joint=A['dc']-Z['dc'],joint_err=float(np.hypot(A['ec'],Z['ec'])),star_mad=float(rob(q)),n=int(k.sum()),n_as_large=int((q>=A['d1']-Z['d1']).sum()));print('   stars MAD %.2f, dropping as much: %d/%d'%(rob(q),(q>=A['d1']-Z['d1']).sum(),k.sum()))
json.dump(dict(nights=N,groups=g,frames=[{k:v for k,v in o.items() if k not in('stars','k')} for o in sorted(O,key=lambda o:o['mjd'])]),open('results/nightly.json','w'),indent=1,default=float)
