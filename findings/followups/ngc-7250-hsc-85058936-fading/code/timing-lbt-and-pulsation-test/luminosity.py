import numpy as np
from scipy.optimize import minimize_scalar
h,c,k=6.626e-27,2.998e10,1.381e-16; Rs,Ls=6.957e10,3.828e33
lam=dict(F555W=.531,F814W=.803,F160W=1.537); ext=dict(F555W=2.855,F814W=1.536,F160W=.512); EB=.153
Bn=lambda n,T:2*h*n**3/c**2/np.expm1(h*n/k/T)
for mu in(31.48,31.63):
  D=10**(mu/5+1)*3.086e18
  for nm,f in {'Oct, F160W published':(58,590,1841),'Oct, F160W 1.0uJy':(58,590,1000),'Oct, F160W 2.5uJy':(58,590,2500),'late Nov':(112,570,1841),'late Nov F160W 1.0':(112,570,1000)}.items():
    F=np.array([a*10**(.4*ext[b]*EB) for a,b in zip(f,lam)]); n=np.array([c/(lam[b]*1e-4) for b in lam]); e=np.array([.2,.08,.15]); best=(9e9,)
    for T in np.arange(1800,5000,10):
      m=np.pi*Bn(n,T)/D**2*1e32; s=np.exp(np.average(np.log(F/m),weights=1/e**2)); x=(((np.log(F/m)-np.log(s))/e)**2).sum()
      if x<best[0]: best=(x,T,np.sqrt(s)/Rs,np.log10(4*np.pi*s*5.67e-5*T**4/Ls))
    print(mu,nm,'chi2 %.1f T %d R %.0f logL %.2f'%best)
# dusty survivor of same L, in Spitzer bands
D=10**(31.48/5+1)*3.086e18; L=10**4.86*Ls
for T in(400,600,800,1000,1500,2500): print('dust T',T,{b:round(float(L*np.pi*Bn(c/(w*1e-4),T)/(5.67e-5*T**4)/(4*np.pi*D*D)*1e29),2) for b,w in dict(F814W=.803,K=2.15,F444W=4.44,I1=3.55,I2=4.49).items()},'uJy')
print('M_F814W(Vega)',-2.5*np.log10(705/3.631e12)-.42-1.536*.153-31.48,'M_F160W(Vega)',-2.5*np.log10(1841/3.631e12)-1.25-.512*.153-31.48)
