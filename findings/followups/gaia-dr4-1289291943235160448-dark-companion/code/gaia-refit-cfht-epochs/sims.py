"""Simulated orbits at the real Gaia epochs, fitted with the finding's Sobol sampler (Gaia only). sims.py part seconds"""
import os;os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,time;sys.path.insert(0,'../../../../code/gaia-dr4-1289291943235160448-dark-companion/');import fit_orbit as F;from gaia_fit import *
part=int(sys.argv[1]);T0=time.time();rng=np.random.default_rng(900+part);G=gaia_data(raw);se=np.hypot(G.sig,.05)
X0=np.column_stack([G.L,G.pf])
z=np.load('post_gaia1.npz');b=z['s'].reshape(-1,9)[z['l'].argmax()][None];r=(G.y-signal(b,G))[0];q=np.linalg.lstsq(G.L/se[:,None],r/se,rcond=None)[0];res=(r-G.L@q)/se;res/=res.std()
def block(y):return dict(name='gaia',t=G.t,y=y,F=G.L,plx=G.pf,east=G.ce,north=G.cn,sig=se,U=np.zeros((len(y),1)))
# name: companion mass, light fraction of the companion in G (0 = dark)
K={'NS1.4':(1.4,0),'NS2.0':(2.,0),'NSNS2.8':(2.8,0),'BH3.8':(3.8,0),'pair':(None,None)}
def one(kind,design='target'):
    M,l=K[kind]
    if design=='target':P=np.exp(rng.uniform(np.log(7),np.log(40)));e=rng.uniform(.6,.96);tp=rng.uniform(2018.0,2018.4)-2017.5
    else:P=np.exp(rng.uniform(np.log(5),np.log(40)));e=rng.uniform(0,.96);tp=rng.uniform(2015.,2019.8)-2017.5
    pl=np.clip(rng.normal(.39,.035),.3,.5);k=1.
    if kind=='pair':            # two equal ordinary dwarfs; blended light shrinks the motion of the photocentre
        m=rng.uniform(.3,.8);M=2*m;MGc=np.interp(m,[.2,.3,.4,.5,.6,.68,.75,.87],[12.3,10.9,9.7,8.6,7.2,6.55,6.13,5.62]);MA=17.662+5*np.log10(pl)-10;f=2*10**(-.4*(MGc-MA));f=f/(1+f);m1=float(m1_of(pl));k=1-f*(m1+M)/M  # a_phot/a_star = 1 - f/(M/(m1+M))
    x=np.array([[np.log(P),e,tp,np.log(M),rng.uniform(-1,1),rng.uniform(-np.pi,np.pi),rng.uniform(0,np.pi),pl,0]])
    y=signal(x,G,k)[0]+se*rng.choice(res,len(se))
    mod=F.Model([block(y)]);r=dict(kind=kind,M=round(M,2),P=round(P,2),e=round(e,2),tp=round(tp+2017.5,2),ci=round(x[0,4],2),plx=round(pl,3),single=round(mod.chi2_single,1))
    try:p=F.posterior(mod,seed=int(rng.integers(1e6)),k=15,each=12)
    except Exception as ex:return {**r,'lo':np.nan}
    m2=p['companion_mass'];r.update(lo=round(m2[0],2),lo16=round(m2[1],2),med=round(m2[2],2),hi=round(m2[4],2),e_med=round(p['eccentricity'][2],3),P_med=round(p['period_yr'][2],1),i_med=round(p['inclination_deg'][2],1),neff=int(p['effective_draws']),bestchi2=round(float(min(mod.solve(*[np.array([v]) for v in(P,e,tp)])[0])),1));return r
if __name__=='__main__':
    print('design,'+'kind,M,P,e,tp,ci,plx,single,lo,lo16,med,hi,e_med,P_med,i_med,neff,bestchi2');j=0;ks=list(K)
    while time.time()-T0<float(sys.argv[2]):
        r=one(ks[j%5]);d='target';j+=1;print(d,*[r.get(c,'') for c in 'kind M P e tp ci plx single lo lo16 med hi e_med P_med i_med neff bestchi2'.split()],sep=',',flush=True)
