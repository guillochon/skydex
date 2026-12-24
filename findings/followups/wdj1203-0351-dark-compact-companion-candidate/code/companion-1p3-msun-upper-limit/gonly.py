import os,time;os.environ['OMP_NUM_THREADS']='1'
from orbit import *;import pickle,sys
sd=int(sys.argv[1]);t0=time.time();F0=Fit('gaia_epochs.csv',jit=.05);A=F0
print('N',F0.ng,'span',F0.t.min(),F0.t.max())
S=seeds(F0,200000,24,seed=sd);print('chi2 best',[round(c,1) for c,_ in S[:8]],[(round(10**t[0],1),round(10**t[6],2),round(t[1]**2+t[2]**2,2)) for c,t in S[:8]],round(time.time()-t0))
sc=np.sqrt(max(1,S[0][0]/(F0.ng-12)));F=Fit('gaia_epochs.csv',jit=.05,scale=sc);print('scale',sc)
c,info=mcmc(F,[(q/sc**2,t) for q,t in S],n=3000,seed=sd);print(info,round(time.time()-t0));np.save(f'post_gaia{sd}.npy',c)
q=lambda v:np.percentile(v,[.135,2.5,16,50,84,97.5,99.865]).round(2);print('P',q(10**c[:,0]));print('M2',q(10**c[:,6]));print('e',q(c[:,1]**2+c[:,2]**2));print('plx',q(c[:,7]))
