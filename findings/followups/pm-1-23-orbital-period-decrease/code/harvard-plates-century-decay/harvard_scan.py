"""Harvard plates: detection, subsets, scrambles, neighbour stars, local period. Usage: harvard_scan.py subsets|scramble|neighbours|period"""
from lib import *
def rep(l,s,m=None):
    b=s.pw(s.m if m is None else m); i=np.unravel_index(b.argmax(),b.shape); j=abs(s.P2-.631877)<9e-5; k=(s.qs<=-1.5)&(s.qs>=-3.2)
    print(f'{l:16s} N={len(s.t)} best {b.max():.1f} at P2={s.P2[i[1]]:.6f} q={s.qs[i[0]]:.1f}; near prediction {b[k][:,j].max():.1f}',flush=True); return b
part=sys.argv[1]
if part=='subsets':
    s=S(load(PF)); s.setup(P2,qs); rep('all',s)
    for l,k in(('mf only',dict(ser=['mf'])),('rb+rh+b+am',dict(ser=['rb','rh','b','am'])),('<1938',dict(hi=1938)),('>=1938',dict(lo=1938)),('ATLAS refcat',dict())):
        x=S(load('raw/dasch_atlas_9622699387.json' if 'refcat' in l else PF,**k)); x.setup(P2,qs); rep(l,x)
if part=='scramble':
    s=S(load(PF)); s.setup(P2,qs); rng=np.random.default_rng(7); o=[];o2=[]
    j=abs(P2-.631877)<9e-5; k=(qs<=-1.5)&(qs>=-3.2); gi=[np.where(s.d.g==g)[0] for g in s.d.g.unique()]
    for _ in range(300):
        z=s.m.copy()
        for i in gi: z[i]=z[rng.permutation(i)]
        b=s.pw(z); o.append(b.max()); o2.append(b[k][:,j].max())
    print('scr max: med %.1f 99%% %.1f max %.1f | predicted window: med %.1f max %.1f'%(np.median(o),np.percentile(o,99),max(o),np.median(o2),max(o2)))
if part=='neighbours':
    b=[]
    for f in sorted(glob.glob('raw/nb/*.json')):
        if len(json.load(open(f)))<50: continue
        d=load(f)
        if len(d)<120: continue
        s=S(d); s.setup(P2,qs); x=s.pw(s.m); j=abs(P2-.631877)<9e-5; k=(qs<=-1.5)&(qs>=-3.2); b.append((x.max(),x[k][:,j].max(),len(d),np.std(d.m)))
    b=np.array(b); print('neighbours',len(b),'max anywhere',np.sort(b[:,0].round(1))[::-1][:6],'median',np.median(b[:,0]).round(1),'near prediction max %.1f'%b[:,1].max(),'median N,sd',np.median(b[:,2]),np.median(b[:,3]).round(2)); np.savetxt('nb.csv',b,fmt='%.2f')
if part=='period':
    s=S(load(PF)); P=.6319*(1+np.arange(-3e-4,3e-4,3e-6)); s.setup(P,np.array([-2.46])); b=s.pw(s.m)[0]; k=P[b>b.max()-1]; tbar=yr(np.average(s.t,weights=s.w**2))
    print('P2(1938.27)=%.6f [%.6f %.6f]'%(P[b.argmax()],k.min(),k.max()),'mean yr',tbar,'tm',yr(tm)); 
    s.setup(np.array([.631397,.6314]),np.array([0.,-2.46])); print('gain at modern period',s.pw(s.m).round(1).tolist())
    # constant-period fit anywhere
    s.setup(P2,np.array([0.])); b=s.pw(s.m)[0]; print('const-period best',b.max().round(1),P2[b.argmax()])
