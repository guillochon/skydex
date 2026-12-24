"""Posterior summary: radius, temperatures, heating power, mass from the distance that the pulsar's DM gives"""
import sys,numpy as np,json
sys.argv=sys.argv[:1]+['nsc']*('nsc' in sys.argv)
import heated_model as lcm
X=[]
for s in(1,2):
    z=np.load(f"out/mc_{s}{'_nsc' if 'nsc' in sys.argv else ''}.npz");c=z['c'];l=z['l'];n=len(c)//2;X.append(c[n:].reshape(-1,c.shape[2]));print('seed',s,'best chi2 %.1f'%(-2*l.max()),'median logM2 %.2f cosi %.2f f %.2f Tb %.0f logL %.2f logd %.2f'%tuple(np.median(X[-1][:,:6],0)))
A=np.vstack(X);rng=np.random.default_rng(1);S=A[rng.choice(len(A),1500)]
R=[]
for v in S:
    m,(T,a,sep,cp)=lcm.model((v[0],v[1],v[2],v[3],v[4],10**v[5]),['G','g','r'])
    n=np.sqrt(a.sum()/4/np.pi);R.append((10**v[0],np.degrees(np.arccos(v[1])),v[2],v[3],(T**4*(T>0)*a*(cp>0)).sum()/(a*(cp>0)).sum(),T.max(),v[4],10**v[5],n,sep/6.957e10,m['g'][16]-m['g'][0],m['r'][16]-m['r'][0],(m['g']-m['r'])[0]-.122,(m['g']-m['r'])[16]-.122))
R=np.array(R);R[:,4]**=.25
names='M2 inc f Tnight Tday_mean Tday_max logLheat d R a dg dr gr_day0 gr_night0'.split()
for i,k in enumerate(names):print(k,np.round(np.percentile(R[:,i],[2.5,16,50,84,97.5]),3))
Q=R[:,8]/R[:,7];print('R/d (Rsun/kpc)',np.percentile(Q,[16,50,84]).round(4))
for dl,dh in((1.5,2.5),(2.5,3.7),(3.7,5)):
    k=(R[:,7]>dl)&(R[:,7]<dh)
    if k.sum()>15:print('d',dl,dh,'n',k.sum(),'M2',np.percentile(R[k,0],[5,50,95]).round(3),'inc',np.percentile(R[k,1],[5,50,95]).round(0),'f',np.percentile(R[k,2],[5,50,95]).round(2),'logL',np.percentile(R[k,6],[5,50,95]).round(2),'R',np.percentile(R[k,8],[5,50,95]).round(2))
v=A[np.argmin([0])] ;b=max(((np.load(f"out/mc_{s}{'_nsc' if 'nsc' in sys.argv else ''}.npz")) for s in(1,2)),key=lambda z:z['l'].max());i=np.unravel_index(b['l'].argmax(),b['l'].shape);v=b['c'][i];ch,C,m,_=lcm.lnp(v,True);print('best',v.round(3),{k:(round(x,1),n) for k,(x,n) in C.items()});np.savez('out/best.npz',v=v,PH=lcm.PH,**m)
