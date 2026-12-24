"""Mass of the giant (pulsation frequency + radius) and of its companion (mass function) for two parallax offsets. Reads orbit_samples.csv."""
import numpy as np,pandas as pd,os
H=os.path.dirname(os.path.abspath(__file__));d=pd.read_csv(os.path.join(H,'orbit_samples.csv'));g=np.random.default_rng(4);n=200000
d=d.iloc[g.integers(0,len(d),n)];f,pa,po=d.f_dyn.values,d.parallax.values,d.orbital_parallax.values
def m2(f,m):
    x=np.full(np.broadcast(f,m).shape,2.5)
    for _ in range(60):x=(f*(x+m)**2)**(1/3)
    return x
pc=lambda v:np.percentile(v,[2.5,16,50,84,97.5]).round(2)
for m in(.66,.9,1.02,1.1,1.2,1.3,1.48,1.7,2.0,2.29):print('giant %.2f -> companion (2.5, 50, 97.5%%)'%m,pc(m2(f,m))[[0,2,4]])
T=g.normal(4620,70,n);AK=g.normal(.045,.02,n);BC=2.27-(T-4600)*.00085+g.normal(0,.04,n);nu=31.1*np.exp(g.normal(0,.09,n))   # microhertz
for z,s in((.057,.006),(.025,.010)):
    p=pa+z+g.normal(0,s,n);L=10**(-.4*(10.182-AK-5*np.log10(100/p)+BC-4.74));R=np.sqrt(L)*(5772/T)**2;M=nu/3090*R**2*np.sqrt(T/5777);c=m2(f,M);l=100*(1-po/p)*c/(c+M)
    print(f'offset {z}: distance {pc(1/p)} radius {pc(R)} giant {pc(M)} companion {pc(c)} companion light % {pc(l)} P(companion<2.12) {np.mean(c<2.12):.3f}')
