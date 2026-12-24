"""Rates needed by each explanation, and the timing forecast."""
import numpy as np
q=-2.46; P=1.2628; day=86400; Pd=2*q*60*P/365.25; r=Pd/(P*day); print('Pdot s/yr %.3f  rel/yr %.3e timescale %.3e'%(Pd,r,-1/r))
dP=-Pd*(2021-1938.3); v=299792*dP/(P*day); print('dP 1938->2021 s',dP,'dv km/s',v,'accel km/s/yr',v/82.7)
yrs=2026.9-1924; X=abs(q)*60*299792.458/1.495979e8; print('path curvature AU',X*(yrs/2)**2, 'line-of-sight excursion au at 1926 from tangent 2021', X*95**2)
G=6.674e-11;M=1.989e30
K=v/2; 
for T in(170,300,1000): print('T',T,'f(m) with K>=%.0f'%K,(K*1e3)**3*T*3.156e7/(2*np.pi*G)/M)
for M1,M2 in((.6,1.),(.6,.5),(.6,2.)):
    # M1 = hot star. rates (Msun/yr)
    con=lambda d,a: r/(3*(1/d*0+ (a-d)/(a*d)*1)) if a!=d else np.nan
    Mt=M1+M2; g=1.3*Mt**2/(M1*M2)
    f=lambda ms:-r/(3*g/Mt+1/Mt-3/ms)
    a=(Mt*(P/365.25)**2)**(1/3)*215.03
    print(M1,M2,'a Rsun %.2f'%a,'conservative transfer from M2: %.2e'%con(M2,M1),'L2 loss from hot %.2e comp %.2e'%(f(M1),f(M2)),'mu a2 %.2f'%(M1*M2/Mt*a*a))
    # magnetic braking RVJ gamma=4, R2=M2 Rsun : Jdot=-3.8e-30 M R^4 w^3 (cgs)
    w=2*np.pi/(P*day); J=M1*M2/Mt*M*1e3*(a*6.957e10)**2*w; Jd=3.8e-30*M2*M*1e3*(M2*6.957e10)**4*w**3*3.156e7; ag=a*6.957e8; gw=64/5*G**3*(M**3)*M1*M2*Mt/(2.998e8**5*ag**4)*1.5*3.156e7
    print('   needed Jdot/J %.2e  MB %.2e  GW Pdot/P %.2e'%(r/3,-Jd/J,-gw))
for y in(2027,2028,2029,2030): 
    f=lambda u:13.01*u+q*u*u
    u0=6.8678; print(y,'vs clock frozen at Nov 2026 period: %.1f min; if decay continues'%(q*(y-2020-u0)**2), 'O-C vs P=1.2628 rel to 2026.87: %.1f'%(f(y-2020)-f(u0)))
