"""Joint fit by grid: A and B share phase (A), delay, A_V, luminosity; free lens magnifications."""
import numpy as np,json,pandas as pd
from fit import L,M,D,C,MABS,bi,TJ,TH,Z,interp
from scipy.special import logsumexp
PHA=np.arange(-20,131,1.);DT=np.arange(50,105.1,5.);AVI=np.arange(0,31,2);AVV=AVI/10.
X=np.linspace(-14,6,161)   # ln s offset grid (around a per-class centre)
def tab(k,ph):   # ph array -> [ph,av,band]
    x=ph+90;i=np.clip(x.astype(int),0,L.shape[1]-2);f=np.clip(x-i,0,1)[...,None,None]
    q=(1-f)*L[k][i][...,AVI,:]+f*L[k][i+1][...,AVI,:];q[x<0]=0;return q
class Fit:
    def __init__(s,obs=D,mla=.25,mlb=.45,mod=.12,modir=.18,avflat=False,mflat=False,dts=DT,lens=(7.8,4.9),same_mu=False):
        s.__dict__.update(locals());s.avp=(np.ones(len(AVV)) if avflat else np.exp(-AVV/.6));s.avp/=s.avp.sum()
    def like(s,k,site,ph,lns):   # -> lnL[ph,av,ns]
        out=0
        for (st,b,mj,y,e,fl) in s.obs:
            if st!=site:continue
            p=(tab(k,ph+(mj-TJ)/(1+Z))[...,bi[b]][...,None]*np.exp(lns)).astype('f4')
            md=s.modir if b in('f300m','f356w','f444w','f277w') else s.mod
            v=e**2+(fl*max(y,0))**2+(md*p)**2
            out=out-.5*((p-y)**2/v+np.log(2*np.pi*v))
        return out
    def template(s,k,full=False):
        m=M[k];mm,ms=MABS[m['cls']]
        if mm is None:c,w=np.log(10**-.3),.6*2.3026     # TDE L in 1e44 erg/s
        else:c,w=-.4*2.3026*mm,.4*2.3026*ms
        if s.mflat and mm is not None:c,w=.4*2.3026*18,.4*2.3026*3.
        la,lb=np.log(s.lens[0]),np.log(s.lens[1]);va=.15**2+s.mla**2;vb=.2**2+s.mlb**2
        # amplitude grid centred on the best amplitude for this template
        ref=tab(k,np.array([30.]))[0,0,bi['f210m']];cen=np.log(150/max(ref,1e-30))
        lns=np.linspace(-3.6,5.4,91)+cen;h=lns[1]-lns[0]
        cov=np.array([[w*w+va,w*w],[w*w,w*w+vb]]);P=np.linalg.inv(cov);da=(lns-c-la)[:,None];db=(lns-c-lb)[None]
        lp=-.5*(P[0,0]*da**2+2*P[0,1]*da*db+P[1,1]*db**2)-np.log(2*np.pi*np.sqrt(np.linalg.det(cov)))+2*np.log(h)
        LA=s.like(k,'A',PHA,lns);tot=np.empty((len(PHA),len(s.dts),len(AVV)))
        Q=np.exp(lp)
        EA=LA-LA.max(-1,keepdims=True);EAx=np.exp(EA)@Q
        store=[]
        g=np.arange(np.floor(PHA[0]-max(s.dts)/(1+Z))-1,PHA[-1]-min(s.dts)/(1+Z)+2.);G=s.like(k,'B',g,lns)
        for j,dt in enumerate(s.dts):
            u=PHA-dt/(1+Z)-g[0];iu=u.astype(int);fu=(u-iu)[:,None,None];LB=(1-fu)*G[iu]+fu*G[iu+1];mb=LB.max(-1,keepdims=True)
            tot[:,j]=np.log(np.maximum((EAx*np.exp(LB-mb)).sum(-1),1e-300))+LA.max(-1)+mb[...,0]
            if full:store.append(LB)
        pr=np.log(s.avp)[None,None]-np.log(len(PHA)*len(s.dts));post=tot+pr;lz=logsumexp(post)
        if not full:return lz,post
        return lz,post,LA,store,lp,lns
    def sample(s,k,n,rng):
        lz,post,LA,LB,lp,lns=s.template(k,True)
        p=np.exp(post-post.max()).ravel();q=rng.choice(p.size,n,p=p/p.sum());i,j,a=np.unravel_index(q,post.shape)
        A=np.empty(n);B=np.empty(n);chi=0
        for u in range(n):
            t=LA[i[u],a[u]][:,None]+LB[j[u]][i[u],a[u]][None]+lp;t=np.exp(t-t.max()).ravel();v=rng.choice(t.size,p=t/t.sum());x,y=divmod(v,len(lns));A[u]=lns[x];B[u]=lns[y]
        m=M[k];mm,ms=MABS[m['cls']];c,w=(np.log(10**-.3),.6*2.3026) if mm is None else (-.4*2.3026*mm,.4*2.3026*ms)
        if s.mflat and mm is not None:c,w=.4*2.3026*18,.4*2.3026*3.
        va=.15**2+s.mla**2;vb=.2**2+s.mlb**2
        pr=1/w**2+1/va+1/vb;mean=(c/w**2+(A-np.log(s.lens[0]))/va+(B-np.log(s.lens[1]))/vb)/pr
        l=mean+rng.normal(size=n)/np.sqrt(pr)
        return dict(k=np.full(n,k),ph=PHA[i],dt=s.dts[j],av=AVV[a],lsA=A,lsB=B,lum=l)
    def best(s,k):   # minimum chi2 within the priors' support, amplitudes free
        lz,post,LA,LB,lp,lns=s.template(k,True)
        i,j,a=np.unravel_index(post.argmax(),post.shape)
        t=LA[i,a][:,None]+LB[j][i,a][None]+lp;x,y=np.unravel_index(t.argmax(),t.shape)
        P=[];R=[]
        for (st,b,mj,yv,e,fl) in s.obs:
            ph=PHA[i]-(0 if st=='A' else s.dts[j]/(1+Z))
            p=float(tab(k,np.array([ph+(mj-TJ)/(1+Z)]))[0,a,bi[b]]*np.exp(lns[x if st=='A' else y]));md=s.modir if b[1]in'34' else s.mod
            P.append(p);R.append((p-yv)/np.sqrt(e**2+(fl*max(yv,0))**2+(md*p)**2))
        return dict(phA=PHA[i],dt=s.dts[j],av=AVV[a],sA_sB=np.exp(lns[x]-lns[y]),chi2=float(np.sum(np.square(R))),pred=P)
GR={'nugent-sn91bg':'Ia','nugent-sn1superc':'Ia (super-C)','Ib/c':'Ib/c','Ib':'Ib/c','Ic':'Ib/c','IIP':'II','IIL':'II','IIn':'IIn','II-pec':'II','Ia':'Ia','SLSN-I':'SLSN-I','TDE':'TDE'}
def _t(a):
    kw,k=a;return Fit(**kw).template(k)[0]
def evid(pool,kw,ks=None):
    ks=range(len(M)) if ks is None else ks
    z=np.array(list(pool.map(_t,[(kw,k) for k in ks],chunksize=8)))
    d=pd.DataFrame(dict(k=list(ks),cls=[GR[M[k]['cls']] for k in ks],name=[M[k]['name'] for k in ks],shape=[M[k]['shape'] for k in ks],lnZ=z))
    return d
def bycls(d):
    return d.groupby('cls').lnZ.apply(lambda v:logsumexp(v)-np.log(len(v)))
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    import time;t0=time.time()
    with ProcessPoolExecutor(3) as p:
        d=evid(p,{});z=bycls(d)
    F=Fit();rows=[]
    for c in z.sort_values(ascending=False).index:
        for k in d[d.cls==c].sort_values('lnZ',ascending=False).k[:3]:
            b=F.best(k);print(c,M[k]['name'],M[k]['shape'],round(d.lnZ[k],2),{a:(np.round(v,2)) for a,v in b.items()})
    print(z.sort_values(ascending=False).round(2));print(time.time()-t0)
    d.to_csv('evidence_default.csv',index=False)
