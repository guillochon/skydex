"""Joint parabola and cubic with free cycle counts. Usage: joint.py fit | q | c   (fit writes best.npz, q and c read it)"""
from lib import *
from scipy.optimize import minimize
W=P0*1440; gr=np.arange(0,W,4.); B=pickle.load(open('tab.pkl','rb')); Z=np.load('tpl.npz')
# modern: seasonal ASAS-SN times with frozen templates; 8 min of extra scatter (JIT) for real jitter
def seas(d,tpl):
    s=np.floor(yr(d.t)+.5); o=[]
    for y in np.unique(s):
        x=d[s==y]
        if len(x)<25: continue
        D=pd.get_dummies(x.g).to_numpy(float); w=1/np.hypot(x.e.to_numpy(),.03); u=yr(x.t).mean()-2020; c0=13*u-2.35*u*u; g=np.arange(-60,60,1.); ch=[]
        for z in g:
            r=x.m.to_numpy()-X(x.t.to_numpy()-(c0+z)/1440,P0,4)@tpl; r=(r-D@np.linalg.lstsq(D*w[:,None],r*w,rcond=None)[0])*w; r=np.clip(r,-4*1.48*np.median(abs(r)),4*1.48*np.median(abs(r))); ch.append(r@r)
        ch=np.array(ch)/min(ch)*len(x); c=np.polyfit(g[abs(g-g[ch.argmin()])<25],ch[abs(g-g[ch.argmin()])<25],2); o.append((u,c0-c[1]/2/c[0],1/np.sqrt(c[0]),len(x)))
    return np.array(o)
sv,sg=seas(asassn('V'),Z['V']),seas(asassn('g'),Z['G'])
JIT=8.
D_=[sv,sg]
def modern(p):
    a,b,q,c=p; R=0
    for s in D_: u=s[:,0]; R+=(((s[:,1]-(a+b*u+q*u*u+c*u**3))**2)/(s[:,2]**2+JIT**2)).sum()
    return R
def old(p,keys='ADPS'):
    a,b,q,c=p; R=0
    for k in keys:
        for o in B[k]:
            u=o['u']; z=(a+b*u+q*u*u+c*u**3-o['ref'])%W; R+=np.interp(z,np.r_[gr,W],np.r_[o['chi'],o['chi'][0]])
    return R
if sys.argv[1]=='fit':
    for n,s in(('V',sv),('g',sg)): print(n,np.round(np.c_[s[:,0]+2020,s[:,1:]],1).tolist())
    def fitq(keys,cub,q0s,c0s):
        L=[]
        for q in q0s:
            for c in c0s:
                # linear solve a,b for the modern set at fixed q,c
                u=np.r_[sv[:,0],sg[:,0]]; y=np.r_[sv[:,1],sg[:,1]]-q*u*u-c*u**3; w=1/np.hypot(np.r_[sv[:,2],sg[:,2]],JIT); A=np.c_[np.ones_like(u),u]
                N=np.linalg.inv((A*w[:,None]**2).T@A); m=N@(A.T@(w*w*y)); sb=np.sqrt(N[1,1]); rho=N[0,1]/N[1,1]
                for d in np.arange(-3,3.1,.5): p=(m[0]+rho*d*sb,m[1]+d*sb,q,c); L.append((modern(p)+old(p,keys),modern(p),*p))
        return np.array(L)
    qs=np.arange(-3.2,-1.5,.005)
    for keys in('', 'PS','A','PSA','D','PSAD'):
        L=fitq(keys,0,qs,[0]); b=L[L[:,0].argmin()]; pr=np.array([L[abs(L[:,4]-q)<1e-6][:,0].min() for q in qs])-b[0]
        i=[j for j in range(1,len(qs)-1) if pr[j]<=pr[j-1] and pr[j]<pr[j+1] and pr[j]<25]; ok=qs[pr<1]
        print(f'{keys or "modern":7s} chi2 {b[0]:.1f} modern {b[1]:.1f} old {b[0]-b[1]:.1f} a {b[2]:.0f} b {b[3]:.2f} q {b[4]:.3f} 1sig [{ok.min():.3f},{ok.max():.3f}] minima',[(round(qs[j],3),round(pr[j],1)) for j in i])
    b0=b; res=minimize(lambda p:modern((*p,0))+old((*p,0)),b[2:5],method='Nelder-Mead'); print('refined quad',res.x.round(4),round(res.fun,2)); p=(*res.x,0)
    for k in'DAPS': print(k,round(old(p,k),1),'blocks',len(B[k]))
    # constant period and random-phase expectations
    print('expected old chi2 at random phase:',{k:round(sum(o['chi'].mean() for o in B[k]),1) for k in B})
    np.savez('best.npz',p=p,sv=sv,sg=sg)

# ---- profiles over curvature q and cubic term c, every cycle count allowed ----
uu=np.r_[sv[:,0],sg[:,0]]; yy=np.r_[sv[:,1],sg[:,1]]; w2=1/(np.r_[sv[:,2],sg[:,2]]**2+JIT**2)
A=np.c_[np.ones_like(uu),uu]; N=np.linalg.inv((A*w2[:,None]).T@A); sb=np.sqrt(N[1,1]); rho=N[0,1]/N[1,1]
def chi(q,c,keys='ADPS',skip=()):
    """vectorised over q for one c, minimised over slope b (and its correlated zero a)"""
    y=yy[:,None]-q*uu[:,None]**2-c*uu[:,None]**3; m=N@(A.T@(w2[:,None]*y)); best=np.full(len(q),1e9)
    for d in np.arange(-3,3.1,.3):
        a=m[0]+rho*d*sb; b=m[1]+d*sb; R=(w2[:,None]*(y-a-b*uu[:,None])**2).sum(0)
        for k in keys:
            for o in B[k]:
                if (k,round(o['u']+2020)) in skip: continue
                u=o['u']; z=(a+b*u+q*u*u+c*u**3-o['ref'])%W; R=R+np.interp(z,np.r_[gr,W],np.r_[o['chi'],o['chi'][0]])
        best=np.minimum(best,R)
    return best
q=np.arange(-3.4,-1.4,.004)
def show(l,**k):
    r=chi(q,0,**k); i=[j for j in range(1,len(q)-1) if r[j]<r[j-1] and r[j]<=r[j+1]]; i=sorted(i,key=lambda j:r[j])[:4]; print(l,[(round(q[j],3),round(r[j]-r.min(),1)) for j in i],'min',round(r.min(),1),'1s',np.round([q[r<r.min()+1].min(),q[r<r.min()+1].max()],3),flush=True)
if sys.argv[1]=='q':
    show('all'); show('no Harvard',keys='APS'); show('Harvard+modern',keys='D'); show('ASAS no 2001',keys='A',skip={('A',2001)}); show('ASAS 2001 removed, all',skip={('A',2001)})
elif sys.argv[1]=='c':
    cs=np.arange(-.012,.0121,6e-5); G=np.array([chi(q,c) for c in cs]); m=G.min(); i=np.unravel_index(G.argmin(),G.shape); print('cubic best',cs[i[0]],q[i[1]],m,'vs c=0',G[abs(cs).argmin()].min())
    p=G.min(1); L=[j for j in range(1,len(cs)-1) if p[j]<p[j-1] and p[j]<=p[j+1] and p[j]<m+16]; print([(round(cs[j]*1e3,2),round(q[G[j].argmin()],3),round(p[j]-m,1)) for j in L])
    np.savez('cub.npz',cs=cs,q=q,G=G)
