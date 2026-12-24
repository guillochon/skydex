"""Stress tests and simulated orbits with the finding's Sobol importance sampler, on my own data. Usage: fast.py var|inj part seconds"""
import os;os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,time,json;sys.path.insert(0,'../../../../code/gaia-dr4-5614271989676116352-dark-companion');import fit_orbit as F;from combined import *
th=raw['th'];SY=np.column_stack([f(k*th) for k in(2,3,4) for f in(np.sin,np.cos)]+[np.nan_to_num(raw['cf'])])*np.array([.5]*6+[.3])
def blk(m=None,parts=None,jit=.06,sc=1.,sys_=False,noplx=False):
    d=raw if m is None else raw[m];G=gaia_data(d);U=np.zeros((len(d),1)) if not sys_ else (SY if m is None else SY[m]);b=[dict(name='gaia',t=G.t,y=G.y,F=G.L,plx=G.pf,east=G.ce,north=G.cn,sig=np.hypot(G.sig*sc,jit),U=U)]
    R=[] if parts is None else parts
    for i,(r,off) in enumerate(R):
        n=len(r);o,z=np.ones(n),np.zeros(n);pa,pd_=pf(r.t.values);t=r.t.values-2017.5;w=list(off.values())[0]
        b.append(dict(name=f'g{i}',t=np.r_[t,t],y=np.r_[r.x,r.y],F=np.column_stack([np.r_[o,z],np.r_[z,o],np.r_[t,z],np.r_[z,t]]),plx=np.r_[pa,pd_],east=np.r_[o,z],north=np.r_[z,o],sig=np.r_[r.ex,r.ey],U=w*np.column_stack([np.r_[o,z],np.r_[z,o]])))
    return merge(b)
def merge(b):
    # the class gives every block its own zero point and motion only through one shared F, as here
    return b
def post(b,k,seed,each=16):
    d=F.posterior(F.Model(b),seed=seed,k=k,each=each);w=d['w'];q=lambda v:[round(x,2) for x in F.quantiles(v,w)];return d,dict(M2=q(d['m2']),P=q(d['P']),e=q(d['e']),lt3=round(float(w[d['m2']<3].sum()),4),neff=int(1/(w@w)))
t=raw['t'];i=np.arange(len(t));N=[new()]
V=dict(gaia=lambda:blk(),new=lambda:blk(parts=N),new_ztf=lambda:blk(parts=[new(),ztf()]),no2024=lambda:blk(parts=[new(('2024',))]),only2024=lambda:blk(parts=[new(('ps1','vphas','2017'))]),nops1=lambda:blk(parts=[new(('ps1',))]),x2=lambda:blk(parts=[new((),2.)]),off5=lambda:blk(parts=[new((),1.,5.)]),scan=lambda:blk(parts=N,sys_=True),jit3=lambda:blk(parts=N,jit=.3),err15=lambda:blk(parts=N,sc=1.5),nofirst6=lambda:blk(t>2015.0,N),nofirstyr=lambda:blk(t>2015.85,N),nolastyr=lambda:blk(t<2019.05,N),odd=lambda:blk(i%2==1,N),even=lambda:blk(i%2==0,N),fov1=lambda:blk(raw['zeta']>0,N),fov2=lambda:blk(raw['zeta']<0,N))
if __name__=='__main__':
    part=int(sys.argv[2]);T0=time.time()
    if sys.argv[1]=='var':
        for v in list(V)[part::3]:
            r=post(V[v](),16,3)[1];print(v,json.dumps(r),flush=True)
    else:
        rng=np.random.default_rng(700+part);out=open(f'injections_{part}.csv','a');D0=joint(raw,[new()]);n0=len(raw)
        z=np.load('post_new.npz');b=z['s'].reshape(-1,9)[z['l'].argmax()][None];r=(D0.y-signal(b,D0))[0];se=np.where(D0.isg,np.hypot(D0.sig,.06),D0.sig);iv=1/se**2;L=D0.L;q=np.linalg.solve((L.T*iv)@L+np.diag(1/np.array(D0.wid)**2),(L.T*iv)@r);res=((r-L@q)/se)[D0.isg];res/=res.std();B=blk(parts=N);j=0
        while time.time()-T0<float(sys.argv[3]):
            M=[1.4,2.,3.,3.,4.4,2.][j%6];j+=1;P=np.exp(rng.uniform(np.log(6),np.log(40)));e=rng.uniform(.2,.85);pl=np.clip(rng.normal(.52,.06),.38,.68);tp=rng.uniform(2014.7,2016.)-2017.5;x=np.array([[np.log(P),e,tp,np.log(M),rng.uniform(-1,1),rng.uniform(-np.pi,np.pi),rng.uniform(0,np.pi),pl,0]])
            n=rng.normal(size=len(D0.y));n[D0.isg]=rng.choice(res,n0);y=signal(x,D0)[0]+se*n+np.r_[np.zeros(n0),np.repeat(rng.normal(0,1.5,2),(len(D0.y)-n0)//2)];B[0]['y'],B[1]['y']=y[:n0],y[n0:]
            try:p=post(B,14,j,24)[1]
            except Exception as ex:print('fail',repr(ex)[:80],flush=True);continue
            print(M,round(P,2),round(e,2),round(tp+2017.5,2),round(x[0,4],2),round(pl,3),*p['M2'],p['neff'],sep=',',file=out,flush=True)
