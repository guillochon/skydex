import numpy as np,pickle,sys
import rv
from rv import *
from astropy.io import fits
from scipy.signal import find_peaks
V=rv.V
D={}
for v in V:
    h=fits.open(f'hst/{v}_crj.fits'); wl=fits.open(f'hst/{v}_sx1.fits')[1].data['WAVELENGTH'][0].astype(float)
    D[v]=(h[1].data.astype(float),h[2].data.astype(float),h[3].data,wl,h[1].header['V_HELIO'] if 'V_HELIO' in h[1].header else 0)
X=np.arange(1024)
P=np.mean([np.nanmedian(D[v][0][:,560:960],axis=1) for v in V],0)
pk,_=find_peaks(P,height=6,prominence=4)
# trace shape from bright rows, per visit common polynomial + star offset
def trace(v,y0,deg=3):
    d=D[v][0]; xs=[];cs=[]
    for x in range(420,1010,30):
        p=np.nanmedian(d[y0-4:y0+5,x-15:x+15],axis=1); p=p-np.sort(p)[:3].mean(); k=np.argmax(p[2:7])+2
        q=np.clip(p[k-1:k+2],0,None); 
        if q.sum()<=0: continue
        xs.append(x); cs.append(y0-4+k+(q[2]-q[0])/q.sum())
    xs=np.array(xs,float);cs=np.array(cs); ok=np.ones(len(xs),bool)
    for _ in range(4):
        c=np.polyfit(xs[ok],cs[ok],deg); r=cs-np.polyval(c,xs); s=max(.03,1.48*np.median(np.abs(r[ok]))); ok=np.abs(r)<3*s
    return c
TR={v:trace(v,727) for v in V}
def prof(z,s,a,s2): return np.exp(-.5*(z/s)**2)+a*np.exp(-.5*(z/s2)**2)
from scipy.special import erf
def pint(z,s): return .5*(erf((z+.5)/s/2**.5)-erf((z-.5)/s/2**.5))
SH=(0.72,0.12,2.4)
def pp(z,sh): return (pint(z,sh[0])+sh[1]*pint(z,sh[2]))/(1+sh[1])
def ext2(v,y0,hw=8,sh=None):
    d,e,q,wl,_=D[v]; tr=np.polyval(TR[v],X); c=[p for p in pk if abs(p-y0)<=hw]; c=[y0]+[p for p in c if p!=y0]
    ys=np.arange(y0-hw-2,y0+hw+3)
    B=d[y0-hw-2:y0+hw+3]; E=e[y0-hw-2:y0+hw+3]; Q=q[y0-hw-2:y0+hw+3]
    xb=np.arange(430,1000,30); blocks=[(x,np.nanmedian(B[:,x-15:x+15],axis=1)) for x in xb]
    t0=tr-tr[700]
    def res(p):
        o=[]
        for x,b in blocks:
            sh_=(p[2],p[3],2.4); A=np.array([np.ones(len(ys))]+[pp(ys-(cc+p[0]+p[1]*(x-700)/300+t0[x]),sh_) for cc in c]).T
            co=np.linalg.lstsq(A,b,rcond=None)[0]; o.append((b-A@co)/np.sqrt(20+np.abs(b)*.5))
        return np.concatenate(o)
    r=least_squares(res,[0,0,.75,.1],bounds=([-1.6,-.8,.5,0],[1.6,.8,1.3,.6]),loss='soft_l1'); p=r.x
    f=np.zeros(1024);fe=np.full(1024,1e9); sh_=(p[2],p[3],2.4)
    for x in range(380,1020):
        A=np.array([np.ones(len(ys))]+[pp(ys-(cc+p[0]+p[1]*(x-700)/300+t0[x]),sh_) for cc in c]).T
        ok=((Q[:,x]&(4|8|128|256|512|8192))==0)&(E[:,x]>0); b=B[:,x]; sg=np.sqrt(E[:,x]**2+(.03*b)**2); co=None
        for it in range(3):
            if ok.sum()<A.shape[1]+2: break
            W=1/sg[ok]**2; M=(A[ok].T*W)@A[ok]+1e-12*np.eye(A.shape[1]); co=np.linalg.solve(M,(A[ok].T*W)@b[ok]); bad=ok&(np.abs(b-A@co)>5*sg)
            if not bad.any(): break
            ok&=~bad
        if co is not None: f[x]=co[1]; fe[x]=np.sqrt(np.linalg.inv(M)[1,1])
    b=fe>1e8; 
    f[b]=np.interp(X[b],X[~b],f[~b])
    return wl[380:1020],f[380:1020],fe[380:1020],p
def norm2(w_,f,e,lo=4000,hi=5650):
    m=(w_>lo-60)&(w_<hi+60); c=cont(w_[m],f[m]); return w_[m],f[m]/c,np.clip(e[m]/c,.003,None)
def rel2(y0,mask=None):
    E_=[ext2(v,y0) for v in V]; sp=[norm2(*x[:3]) for x in E_]; vs=np.zeros(len(V))
    for it in range(5):
        r=np.array([fit(*sp[i],tmpl([s for j,s in enumerate(sp) if j!=i],[q for j,q in enumerate(vs) if j!=i]),mask) for i in range(len(V))]); new=r[:,0]-r[:,0].mean()
        if np.max(np.abs(new-vs))<.5: vs=new;break
        vs=new if it<2 else .5*(vs+new)
    m=lambda a:(a>4500)&(a<5600)
    return dict(row=y0,v=vs,e=r[:,1],c2=r[:,2],flux=np.array([np.median(f[m(a)]) for a,f,e,p in E_]),snr=np.array([np.median(f[m(a)]/e[m(a)]) for a,f,e,p in E_]),p=np.array([x[3] for x in E_]),sp=sp)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as PE
    print([(int(y),round(float(P[y]))) for y in pk if 880<y<905])
    o=[int(y) for y in sorted(pk,key=lambda y:-P[y]) if 20<y<1000][:36]
    t892=[y for y in (891,892) if y in o]; print(t892)
    with PE(3) as ex: R=list(ex.map(rel2,o,chunksize=1))
    pickle.dump((V,rv.T,R),open('hst/rv2.pkl','wb'))
    for r in R[:20]: print(r['row'],'%.0f'%r['flux'].mean(),'snr %.0f'%r['snr'].mean(),np.round(r['v']).astype(int),'e %.1f sd %.1f c2 %.2f'%(np.median(r['e']),np.std(r['v'],ddof=1),np.median(r['c2'])),np.round(np.median(r['p'],0),2))
