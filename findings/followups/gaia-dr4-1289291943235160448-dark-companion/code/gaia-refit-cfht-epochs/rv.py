"""Velocity forecast, priors and mass odds from the posterior with all data."""
from combined import *
s=np.load('post_all.npz');z=np.concatenate([s['s'].reshape(-1,9),np.load('post_all2.npz')['s'].reshape(-1,9)]);l=np.concatenate([s['l'].ravel(),np.load('post_all2.npz')['l'].ravel()]);m=np.exp(z[:,3]);w=np.where(m<30,m,0);rng=np.random.default_rng(0);z=z[rng.choice(len(z),40000,p=w/w.sum())]
P,e,tp,M2,ci,om,pl=np.exp(z[:,0]),z[:,1],z[:,2]+2017.5,np.exp(z[:,3]),z[:,4],z[:,5],z[:,7];M1=m1_of(pl);si=np.sqrt(1-ci**2);a1=((M1+M2)*P*P)**(1/3)*M2/(M1+M2);K=2*np.pi*4.74047*a1*si/P/np.sqrt(1-e*e)
def v(t):
    E=kep(2*np.pi*(t-tp)/P,e);nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2));return K*(np.cos(nu+om)+e*np.cos(om))
q=lambda x:np.percentile(x,Q).round(2)
for n,x in dict(P=P,e=e,peri=tp,next=tp+P,K=K,M1=M1,d=1/pl,M2=M2,f=M2**3/(M1+M2)**2,inc=np.degrees(np.arccos(ci)),q_au=((M1+M2)*P*P)**(1/3)*(1-e)).items():print(n,q(x))
print('next peri before 2028,2030,2032,2035,2040',[(tp+P<y).mean().round(3) for y in(2028,2030,2032,2035,2040)])
T=np.array([2027.1,2027.5,2028.1,2028.5,2029.1,2030.1,2031.1,2032.1,2034.1,2036.1]);W=np.array([v(t) for t in T])
for k in range(1,len(T)):x=abs(W[k]-W[0]);print('2027.1 ->',T[k],q(x),'P>1 %.2f P>3 %.2f'%((x>1).mean(),(x>3).mean()))
for n in(4,6,8):
    R=np.ptp(np.array([v(2027.1+j) for j in range(n+1)]),0);print('yearly range over',n,'yr',q(R),'P<0.5 %.3f P<1 %.3f'%((R<.5).mean(),(R<1).mean()),'given M2<2.2 median',np.median(R[M2<2.2]).round(2),'M2>3',np.median(R[M2>3]).round(2))
print('mass odds flat prior: <1.4,<2.2,2.2-3,>3,>4.4,>5',[(np.mean((M2>a)&(M2<b))).round(4) for a,b in((0,1.4),(0,2.2),(2.2,3),(3,99),(4.4,99),(5,99))])
wl=1/M2;wl/=wl.sum();print('flat in ln M:',[round(wl[(M2>a)&(M2<b)].sum(),4) for a,b in((0,1.4),(0,2.2),(2.2,3),(3,99),(4.4,99),(5,99))])
np.savez('rv.npz',T=np.arange(2010,2040,.04),V=np.array([v(t) for t in np.arange(2010,2040,.04)])[:,:200],M2=M2)
print('best log-posterior by mass bin',[(b,round(l[(m>b)&(m<b*1.15)].max()-l.max(),1)) for b in(1.6,1.8,2.,2.2,2.5,3,3.5,4,5,7,10,15) if ((m>b)&(m<b*1.15)).any()])
