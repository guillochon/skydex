import numpy as np,json
G,c,Ms,yr,pc=6.674e-11,2.998e8,1.989e30,3.15576e7,3.0857e16;P=298.3106
def mc(fd,f): return ((fd*5/96/np.pi**(8/3)/f**(11/3))**.6)*c**3/G/Ms
def fdgw(m,f): return 96/5*np.pi**(8/3)*(G*m*Ms/c**3)**(5/3)*f**(11/3)
def strain(m,f,d): return 2*(G*m*Ms)**(5/3)*(np.pi*f)**(2/3)/c**4/(d*pc)
def Sn(f,conf=True): # Robson, Cornish & Liu 2019, 4 yr
    L=2.5e9;fs=19.09e-3;Po=(1.5e-11)**2*(1+(2e-3/f)**4);Pa=(3e-15)**2*(1+(.4e-3/f)**2)*(1+(f/8e-3)**4)
    s=10/3/L**2*(Po+4*Pa/(2*np.pi*f)**4)*(1+.6*(f/fs)**2)
    if conf: s+=9e-45*f**(-7/3)*np.exp(-f**.138-221*f*np.sin(521*f))*(1+np.tanh(1680*(.00113-f)))
    return s
def snr(m,f,d,T=4): return np.sqrt(16/5*strain(m,f,d)**2*T*yr/Sn(f))
if __name__=='__main__':
    for nm,Pd in (('16-yr mean',6.63e-12),('ZTF 2018-25',8.8e-12)):
        for k,lab in ((1,'P_orb=298.3'),(2,'P_orb=596.6')):
            Po=k*P;f=2/Po;fd=2*k*Pd/Po**2;m=mc(fd,f);print(nm,lab,'f_gw mHz %.3f fdot %.2e Mc %.3f  equal-mass M %.3f; h(1kpc) %.2e SNR4yr 1kpc %.0f 2kpc %.0f 5kpc %.0f'%(f*1e3,fd,m,m*2**.2,strain(m,f,1e3),snr(m,f,1e3),snr(m,f,2e3),snr(m,f,5e3)), 'merger/tau Myr %.2f'%(3/8*f/fd/yr/1e6))
            for M1 in (.5,.7,1.0):
                M2=[x for x in np.linspace(.01,1.2,12000) if (M1*x)**.6/(M1+x)**.2<=m][-1];print('    M1',M1,'M2 %.3f'%M2)
    # Roche-filling donor: minimum mass on zero-temperature helium relation (Verbunt & Rappaport 1988)
    def Rwd(M): x=(M/1.44)**(1/3);Mp=.00057;return .0114*np.sqrt(x**-2-x**2)*(1+3.5*(M/Mp)**(-2/3)+Mp/M)**(-2/3)
    def rl(q): return .49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)))
    Rs=6.957e8
    for k in (1,2):
        for M1 in (.3,.6,1.0):
            a=lambda M2:(G*(M1+M2)*Ms*(k*P/2/np.pi)**2)**(1/3)/Rs
            x=np.linspace(.01,M1 if M1<.6 else .6,4000);g=[rl(m/M1)*a(m)-Rwd(m) for m in x];i=[j for j in range(len(x)-1) if g[j]<0<=g[j+1]];print('k',k,'M1',M1,'cold He donor fills lobe at M2=',x[i[0]] if i else None,'R2 %.4f a %.4f'%(Rwd(x[i[0]]),a(x[i[0]])) if i else '')
    # mass-transfer rate needed when GW inspiral is partly cancelled (Marsh et al. 2004), donor M2
    out=[]
    for M1,M2 in ((.5,.14),(.7,.15),(.9,.17),(1.0,.17),(.55,.27)):
        q=M2/M1;m=(M1*M2)**.6/(M1+M2)**.2;f=2/P;gw=fdgw(m,f)/f;ob=7.45e-17*298.31;ob2=9.9e-17*298.31
        rh=.0883-.04858*np.log10(q)+.11489*np.log10(q)**2+.020475*np.log10(q)**3 # Verbunt & Rappaport circularisation radius
        rh=.0883+.04858*np.log10(1/q)+.11489*np.log10(1/q)**2-.020475*np.log10(1/q)**3
        a=(G*(M1+M2)*Ms*(P/2/np.pi)**2)**(1/3);R1=Rwd(M1)*Rs
        for lab,br in (('direct impact',1-q-np.sqrt((1+q)*rh)),('disc',1-q)):
            md=M2*Ms*(gw-ob)/3/br;L=G*M1*Ms*md*(1/R1-1/a)*1e7
            print('M1 %.2f M2 %.2f Mc %.3f GW fdot %.2e observed/GW %.2f %s bracket %.2f Mdot %.1e Msun/yr Lacc %.1e erg/s SNR4yr@2kpc %.0f @5kpc %.0f'%(M1,M2,m,gw*f/2,ob/gw,lab,br,md*yr/Ms,L,snr(m,f,2e3),snr(m,f,5e3)))
