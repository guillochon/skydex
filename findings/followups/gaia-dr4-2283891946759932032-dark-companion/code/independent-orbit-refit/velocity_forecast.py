import sys
import combined as comb;from combined import *;import sampler as fast,json
raw['w']+=.0533*raw['pf'];D=combo(raw,('ps1','ztf'));s,l,a=fast.run(D,seed=21,N=80,burn=10000,n=8000,thin=20);show('all rv',s,l,a);np.savez('post_all.npz',s=s,l=l);z=s.reshape(-1,9)
z=z[np.random.default_rng(0).choice(len(z),20000)];P,e,tp,M2,ci,w,pl=np.exp(z[:,0]),z[:,1],z[:,2]+2017.5,np.exp(z[:,3]),z[:,4],z[:,5],z[:,7];M1=m1_of(pl);si=np.sqrt(1-ci**2)
a1=M2*((M1+M2)*P*P)**(1/3)/(M1+M2);K=2*np.pi*4.74047*a1*si/P/np.sqrt(1-e*e)
def v(t):   # relative line-of-sight velocity of the star; overall sign unknown from astrometry
    E=kep(2*np.pi*(t-tp)/P,e);nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2));return K*(np.cos(nu+w)+e*np.cos(w))
q=lambda x:np.percentile(x,[2.5,16,50,84,97.5]).round(1)
print('K',q(K),'next peri',q(tp+P),'a AU',q(((M1+M2)*P*P)**(1/3)),'peri AU',q(((M1+M2)*P*P)**(1/3)*(1-e)))
lo,hi=M2<3.5,M2>5;print('K | M2<3.5',q(K[lo]),lo.sum(),' M2>5',q(K[hi]))
T=np.arange(2027.0,2031.01,.25);V=np.array([v(t) for t in T]);print('median |dv| from 2027.0');
for t0 in(0,1,2):
    print(T[t0],[(float(T[j]),float(np.median(abs(V[j]-V[t0])).round(1)),float((abs(V[j]-V[t0])<2).mean().round(3))) for j in range(t0+1,len(T))])
best=sorted([(float((abs(V[j]-V[i])<3).mean().round(4)),float(np.median(abs(V[j]-V[i])).round(1)),float(T[i]),float(T[j])) for i in range(len(T)) for j in range(i+1,len(T))])[:8];print('best pairs (P(|dv|<3))',best)
R=np.array([np.ptp(V[[0,2,4,6,8]],axis=0)]);print('range over 5 half-yearly epochs 2027.0-2029.0',q(R),'P(<5)',(R<5).mean(),'P(<2)',(R<2).mean())
r5=np.ptp(V[[0,2,4,6,8,10,12]],axis=0);print('7 epochs to 2030.0',q(r5),(r5<5).mean(),(r5<3).mean())
np.savez('rv.npz',T=np.arange(2014,2031,.05),V=np.array([v(t) for t in np.arange(2014,2031,.05)])[:,:300],M2=M2[:300])
# RV mass function check: smallest M2 for a given K
