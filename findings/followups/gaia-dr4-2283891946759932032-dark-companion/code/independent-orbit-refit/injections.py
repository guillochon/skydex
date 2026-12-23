import sys
import combined as comb;from combined import *;import sampler as fast,time
k=int(sys.argv[1]);T0=time.time();rng=np.random.default_rng(100+k);out=open(f'injections_{k}.csv','a')
raw['w']+=.0533*raw['pf'];D0=combo(raw,('ps1','ztf'))
z=np.load('post_all.npz');b=z['s'].reshape(-1,9)[z['l'].argmax()][None];r=(D0.y-signal(b,D0))[0];se=np.where(D0.isg,np.hypot(D0.sig,.14),D0.sig);iv=1/se**2;L=D0.L
q=np.linalg.solve((L.T*iv)@L+np.diag(1/np.array(D0.wid)**2),(L.T*iv)@r);res=(r-L@q)/se;rg=res[D0.isg];rg=rg/rg.std();i=0
while time.time()-T0<float(sys.argv[2]):
    M=[1.0,1.4,2.0,3.0,7.0][(i+k)%5];i+=1
    P=np.exp(rng.uniform(np.log(5),np.log(12)));e=rng.uniform(.2,.85);tp=rng.uniform(1.9,3.1);pl=np.clip(rng.normal(.73,.07),.55,.95)
    th=np.array([[np.log(P),e,tp,np.log(M),rng.uniform(-1,1),rng.uniform(-np.pi,np.pi),rng.uniform(0,np.pi),pl,np.log(.14)]])
    n=rng.normal(size=len(D0.y));n[D0.isg]=rng.choice(rg,D0.isg.sum());y=signal(th,D0)[0]+se*n          # Gaia noise: bootstrap of the real normalised residuals
    D=Data(D0.t,D0.ce,D0.cn,D0.pf,y,D0.sig,D0.L,D0.wid,D0.isg);s,l,a=fast.run(D,seed=k*1000+i,N=40,burn=6000,n=3500,thin=10,seeds=20000)
    print(M,round(P,2),round(e,2),round(tp,2),round(th[0,4],2),*np.exp(np.percentile(s[:,:,3],[2.5,16,50,84,97.5])).round(3),round(rhat(s),2),sep=',',file=out,flush=True)
