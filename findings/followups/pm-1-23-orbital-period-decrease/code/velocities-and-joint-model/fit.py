"""Joint fit of the PM 1-23 light curves and velocities. Usage: fit.py [fit|variants|profile]. Star 1 = absorption star, star 2 = wind star."""
import os,sys,csv,numpy as np
from multiprocessing import Pool
from scipy.optimize import least_squares
from binary_model import *
HERE=os.path.dirname(os.path.abspath(__file__))
rows=lambda n:list(csv.DictReader(open(os.path.join(HERE,n))))
PH=np.linspace(0,1,51)[:-1]+.01; W=(4770.,5510.,6230.); FL=.008   # FL: error floor, mag
_l=rows('lightcurve_bins.csv'); LC={b:np.array([[float(r[k]) for k in('phase','rel_mag','err','n')] for r in _l if r['band']==b]) for b in 'gVr'}
_v=rows('velocities.csv'); col=lambda k:np.array([float(r[k]) for r in _v]); rp=col('phase'); r1=col('oiii5592_kms'); e1=np.hypot(col('oiii5592_err'),8); kr=rp<.84
KP=(285.,55.)     # wind-star amplitude: broad, covers 4686/5412 centroids and the CCF
# parameters: q=M2/M1, inc deg, f1,f2 (lobe fraction; contact: f1 = fillout; pseudo: f2 = radius/separation), T2/T1, tau (wind), K1+K2 sum, gamma, dphi, as (sin term), l3
NAMES=['q','inc','f1','f2','tr','tau','Ksum','gam','dph','as','l3']  
def model(p,cls,T1=35e3,nt=32,alb=1.,beta=.25,ph=PH,u1=.25,u2=.25):
    q,inc,f1,f2,tr,tau,Ks,gam,dph,a,l3=p; ct=f1 if cls=='contact' else None
    a1=dict(pseudo=(f1,.8),semi1=(1.,f2),semi2=(f1,1.),double=(1.,1.)).get(cls,(f1,f2))
    x=np.r_[(ph-dph)%1,(rp-dph)%1]; F,V,R1,R2=binary(x,q,np.radians(inc),a1[0],a1[1],T1,T1*tr,W,tau=tau,nt=nt,alb=alb,beta=beta,contact=ct,u1=u1,u2=u2+(.55 if cls=='pseudo' else 0),sph=f2 if cls=='pseudo' else None); n=len(ph); mags={}
    for b,(u,v) in zip('gVr',F):
        y=u[:n]+v[:n]; y=y/y.mean(); y=(y+l3)/(1+l3)+a*np.sin(2*np.pi*ph); m=-2.5*np.log10(np.clip(y,1e-3,None)); mags[b]=m
    return mags,gam+V[n:]*Ks/np.sin(np.radians(inc)),R1,R2,F
def resid(p,cls,use_vs=False,full=False,bands='gVr',half=0,noK=False,norv=False,fl=FL,novs=False,noew=False,**k):
    m,v,R1,R2,F=model(p,cls,**k); q,inc,Ks=p[0],p[1],p[6]; o=[]
    for b in 'gVr':
        d=LC[b]; y=np.interp(d[:,0],np.r_[PH[-1]-1,PH,PH[0]+1],np.r_[m[b][-1],m[b],m[b][0]]); e=np.hypot(d[:,2],fl); e=np.where((b in bands)&((half==0)|((half==1)==(d[:,0]<.5))),e,50.); r=(d[:,1]-y)/e; w=1/e; r-=w*(r*w).sum()/(w*w).sum(); o.append(r)
    o.append(((r1-v)/e1)[kr]*(0 if norv else 1)); K2=Ks/(1+q); o.append([(K2-KP[0])/KP[1]*(.05 if noK else 1)])
    vs=R1*Ks
    n=len(PH); d1=np.mean(F[1][0][:n])/np.mean(F[1][0][:n]+F[1][1][:n]); ewi=.55/d1
    if use_vs: o.append([(vs-140.)/30.*(0 if novs else 1)]); o.append([(ewi-.75)/.2*(0 if noew else 1)])
    if full: return o,m,v,R1,R2,F,vs
    return np.concatenate(o)
LO=np.array([.1,35,.3,.15,.5,0,180,30,-.03,-.03,0.]); HI=np.array([.9,90,1,1,3.,3.,480,120,.03,.03,.02])
FREE=dict(pseudo=[0,1,2,3,4,5,6,7,8,9],det=[0,1,2,3,4,6,7,8,9],detw=[0,1,2,3,4,5,6,7,8,9],semi1=[0,1,3,4,6,7,8,9],semi1w=[0,1,3,4,5,6,7,8,9],semi2=[0,1,2,4,6,7,8,9],semi2w=[0,1,2,4,5,6,7,8,9],contact=[0,1,2,4,6,7,8,9],contactw=[0,1,2,4,5,6,7,8,9],double=[0,1,4,6,7,8,9],doublew=[0,1,4,5,6,7,8,9])
def run(a):
    name,seed,opt=a; cls=name.rstrip('w') if name not in('detw',) else 'det'; fr=FREE[name]; rng=np.random.default_rng(seed); lo,hi=LO.copy(),HI.copy()
    opt=dict(opt); tl=opt.pop('trmin',None); 
    if tl: lo[4]=tl
    if cls=='contact': lo[2],hi[2]=0,1
    fk=opt.pop('ksum',None)
    if fk: lo[6],hi[6]=fk-.5,fk+.5
    if cls=='det': hi[2]=hi[3]=.995
    if cls=='pseudo': lo[3],hi[3]=.1,.62
    st=opt.pop('starts',[]); nr=opt.pop('nr',2); best=None
    def f(x):
        p=np.array([.25,70,.8,.6,1.4,0,350,75,0,0,0.]); p[fr]=x
        return resid(p,cls,**opt)
    X=lo[fr]+rng.random((60,len(fr)))*(hi-lo)[fr]; c=[(f(x)**2).sum() for x in X]; 
    for x0 in [X[j] for j in np.argsort(c)[:nr]]+[np.array(z)[fr] for z in st]:
        s=least_squares(f,np.clip(x0,lo[fr]+1e-6,hi[fr]-1e-6),bounds=(lo[fr],hi[fr]),x_scale=(hi-lo)[fr],diff_step=.004,max_nfev=30)
        if best is None or s.cost<best[0]: best=(s.cost,s.x)
    p=np.array([.25,70,.8,.6,1.4,0,350,75,0,0,0.]); p[fr]=best[1]; return name,seed,2*best[0],p
def show(name,c2,p,**opt):
    cls='det' if name=='detw' else name.rstrip('w'); o,m,v,R1,R2,F,vs=resid(p,cls,full=True,**opt); q=p[0]; Ks=p[6]; s=np.sin(np.radians(p[1])); M=1.0361e-7*(Ks/s)**3*1.2628; a=Ks/s*1.2628*86400/2/np.pi/6.957e5; n=len(PH)
    print(f'{name:9s} chi2 {c2:7.1f}  g {np.sum(o[0]**2):.0f} V {np.sum(o[1]**2):.0f} r {np.sum(o[2]**2):.0f} RV {np.sum(o[3]**2):.0f}/{len(o[3])} K2 {o[4][0]:+.1f}s | q {q:.2f} i {p[1]:.0f} f1 {p[2]:.2f} f2 {p[3]:.2f} T2/T1 {p[4]:.2f} tau {p[5]:.2f} Ks {Ks:.0f} dph {p[8]:.3f} as {p[9]:.4f} | M1 {M/(1+q):.1f} M2 {M*q/(1+q):.1f} R1 {R1*a:.1f} R2 {R2*a:.1f} L2/L1(V) {np.mean(F[1][1][:n])/np.mean(F[1][0][:n]):.2f} vsini1 {vs:.0f} EW4542 needed {.55*(1+np.mean(F[1][1][:n])/np.mean(F[1][0][:n])):.2f} rot/EW pulls {[round(float(x[0]),1) for x in o[5:]]}',flush=True)

ST={(r['set'],r['model']):[float(r[k]) for k in NAMES] for r in rows('starts.csv')}
BASE=dict(use_vs=True,trmin=1.,nr=1)
VAR={'baseline':{},'gravity darkening 0.1':dict(beta=.1),'albedo 0.5':dict(alb=.5),'albedo 0':dict(alb=0.),'T1 30 kK':dict(T1=30e3),'T1 42 kK':dict(T1=42e3),'limb darkening 0.1':dict(u1=.1,u2=.1),'limb darkening 0.45':dict(u1=.45,u2=.45),'error floor 0.015':dict(fl=.015),'g only':dict(bands='g'),'V only':dict(bands='V'),'r only':dict(bands='r'),'phase 0-0.5':dict(half=1),'phase 0.5-1':dict(half=2),'no wind-star K':dict(noK=True),'no O III velocities':dict(norv=True),'no rotation':dict(novs=True),'no line strength':dict(noew=True)}
def phys(p,cls,opt):
    o,m,v,R1,R2,F,vs=resid(p,cls,full=True,**opt); s=np.sin(np.radians(p[1])); q=p[0]; T=1.0361e-7*(p[6]/s)**3*1.2628; a=p[6]/s*1.2628*86400/2/np.pi/6.957e5; n=len(PH); L=F[1][1][:n].mean()/F[1][0][:n].mean()
    return dict(M1=T/(1+q),M2=T*q/(1+q),R1=R1*a,R2=R2*a,K1=p[6]*q/(1+q),K2=p[6]/(1+q),i=p[1],fill1=p[2],fill2=p[3],T2_T1=p[4],tau=p[5],L2_L1=L,EW4542=.55*(1+L),vsini1=vs,rms_g=1000*np.std(o[0]*np.hypot(LC['g'][:,2],FL)))
def go(j): t,n,s,o=j; return (t,n)+run((n,s,o))[2:]
def table(J,out):
    with Pool(3) as P: R=P.map(go,J,chunksize=1)
    best={}
    for t,n,c,p in R:
        if (t,n) not in best or c<best[t,n][0]: best[t,n]=(c,p)
    with open(out,'w',newline='') as h:
        w=None
        for (t,n),(c,p) in best.items():
            cls='det' if n=='detw' else n.rstrip('w'); d=dict(case=t,model=n,chi2=round(float(c),1),**{k:round(float(x),3) for k,x in phys(p,cls,dict(use_vs=True)).items()})
            if w is None: w=csv.DictWriter(h,d.keys()); w.writeheader()
            w.writerow(d); print(d,flush=True)
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'fit'
    if mode=='fit':
        J=[]
        for n in('contactw','doublew','semi1w','semi2w','detw','pseudo'):
            st=[ST['spec',n]]
            if n=='semi2w': d=list(ST['spec','doublew']); d[2]=.99; st.append(d)
            if n=='detw': d=list(ST['spec','doublew']); d[2]=d[3]=.985; st.append(d)
            J+=[('spectral constraints',n,s,dict(BASE,starts=st if s==0 else [])) for s in range(2)]
        for n in('contactw','detw','semi2w'): J.append(('no spectral constraints',n,0,dict(BASE,noew=True,novs=True,starts=[ST['free',n]]))); J.append(('no line strength',n,0,dict(BASE,noew=True,starts=[ST['free',n],ST['spec',n]])))
        table(J,os.path.join(HERE,'results.csv'))
    elif mode=='variants': table([(k,n,0,dict(BASE,starts=[ST['spec',n]],**v)) for k,v in VAR.items() for n in('contactw','doublew')],os.path.join(HERE,'variants.csv'))
    elif mode=='profile': table([(f'K1+K2={k}','contactw',0,dict(BASE,ksum=float(k),starts=[ST['spec','contactw'],ST['free','contactw']])) for k in range(200,401,20)],os.path.join(HERE,'mass_profile.csv'))
