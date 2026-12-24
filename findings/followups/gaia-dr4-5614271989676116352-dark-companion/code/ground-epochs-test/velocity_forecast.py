from combined import *
z=np.load('post_new.npz')['s'].reshape(-1,9);z=z[np.random.default_rng(0).choice(len(z),20000)];P,e,tp,M2,ci,w,pl=np.exp(z[:,0]),z[:,1],z[:,2]+2017.5,np.exp(z[:,3]),z[:,4],z[:,5],z[:,7];M1=m1_of(pl);si=np.sqrt(1-ci**2)
a=((M1+M2)*P*P)**(1/3);a1=a*M2/(M1+M2);K=2*np.pi*4.74047*a1*si/P/np.sqrt(1-e*e)
def v(t):
    E=kep(2*np.pi*(t-tp)/P,e);nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2));return K*(np.cos(nu+w)+e*np.cos(w))
q=lambda x:np.percentile(x,Q).round(2)
nx=tp+P
print('K',q(K),'peri',q(tp),'next',q(nx),'a',q(a),'q',q(a*(1-e)),'d',q(1/pl),'M1',q(M1),'plx',q(pl),'a_phot mas',q(a1*pl))
T=np.arange(2027.,2036.01,.25);V=np.array([v(t) for t in T]);
for t0 in(0,4):
    print('from',T[t0]);
    for j in range(t0+1,len(T),2 if t0==0 else 4):x=abs(V[j]-V[t0]);print('  ',T[j],q(x),'P(<1)',(x<1).mean().round(3),'P(<3)',(x<3).mean().round(3))
for ep in([0,4,8],[0,2,4,6,8],[0,4,8,12,16]):R=np.ptp(V[ep],0);print('range',T[ep],q(R),'P<1',(R<1).mean().round(4),'P<3',(R<3).mean().round(4))
print('rate now km/s/yr',q(abs(v(2027.2)-v(2026.95))*4))
f=M2**3/(M1+M2)**2;print('f',q(f),'P(M2>x)',{x:(M2>x).mean().round(4) for x in(2.2,3,4.4,5,10)})
np.savez('rv.npz',T=np.arange(2010,2036,.05),V=np.array([v(t) for t in np.arange(2010,2036,.05)])[:,:200],M2=M2[:200])
d=np.genfromtxt('../../../../code/gaia-dr4-5614271989676116352-dark-companion/absolute_magnitude.csv',delimiter=',',names=True);c=np.cumsum(d['density']);print('MG+AG prior',np.interp([.025,.16,.5,.84,.975],c/c[-1],d['MG_plus_AG']))
