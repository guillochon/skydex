"""Can ordinary stars be the companion? Largest size of the Gaia (photocentre) orbit, scaled to parallax and period, against the measured one."""
from combined import *
s=np.load('post_all.npz')['s'].reshape(-1,9);rng=np.random.default_rng(0);z=s[rng.choice(len(s),20000)];M2=np.exp(z[:,3]);M1=m1_of(z[:,7]);need=M2/(M1+M2)**(2/3);q=np.percentile(need,[.1,2.5,16,50]);print('needed scale: 0.1,2.5,16,50%',q.round(3))
MM=[.1,.15,.2,.3,.4,.5,.6,.68,.75,.87,.95,1.1];MG=[15.,13.6,12.3,10.9,9.7,8.6,7.2,6.55,6.13,5.62,5.,4.2]
L=lambda m:10**(-.4*np.interp(m,MM,MG));m=np.arange(.1,1.1,.01)
def scale(M,l,m1):f=l/(l+L(m1));return (M/(m1+M)-f)*(m1+M)**(1/3)
for m1 in(.7,.8,.88,.95):
    one=scale(m,L(m),m1);two=scale(2*m,2*L(m),m1);wd=scale(1.35+m,L(m),m1)
    print('visible',m1,'one dwarf max %.3f (m=%.2f)'%(one.max(),m[one.argmax()]),'two dwarfs %.3f (m=%.2f)'%(two.max(),m[two.argmax()]),'massive WD+dwarf %.3f (m=%.2f)'%(wd.max(),m[wd.argmax()]),'| dark: WD1.35 %.3f NS1.4 %.3f NS2.0 %.3f NS2.2 %.3f 2xNS1.4 %.3f 2xWD1.2 %.3f BH5 %.3f'%tuple(scale(M,0,m1) for M in(1.35,1.4,2.,2.2,2.8,2.4,5.)))
for k,M in(('NS1.4',1.4),('NS2.0',2.),('2.2',2.2),('2xNS',2.8)):print(k,'share of posterior at or below this scale',(need<=scale(M,0,.88)).mean().round(4))
