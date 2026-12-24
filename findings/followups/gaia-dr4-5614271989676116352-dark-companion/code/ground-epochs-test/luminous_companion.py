import numpy as np
M=np.array([1.25,1.1,1.0,.95,.87,.78,.73,.68,.63,.57,.50,.40,.30,.20,.12,.08]);G=np.array([3.6,4.2,4.7,5.0,5.6,6.1,6.5,7.0,7.5,8.2,8.9,9.9,11.,12.4,14.5,17.]);F=lambda m:10**(-.4*np.interp(-np.asarray(m),-M,G))
z=np.load('post_new.npz')['s'].reshape(-1,9)
from orbit_model import m1_of
M2=np.exp(z[:,3]);m=m1_of(z[:,7]);f=M2**3/(m+M2)**2;fq=np.percentile(f,[.15,2.5,16,50]);print('needed f',fq.round(3),'f 97.5 limit')
for m1 in(.7,.75,.85):
    for lab,n in(('single dwarf',1),('equal close pair',2)):
        s=np.linspace(.08,m1,400);k=n*s/(m1+n*s)-n*F(s)/(F(m1)+n*F(s));ff=k**3*(m1+n*s);j=ff.argmax();print(m1,lab,'max f %.3f at each %.2f; orbit too small by (97.5%% lim) %.2f, median %.2f'%(ff[j],s[j],(fq[1]/ff[j])**(1/3),(fq[3]/ff[j])**(1/3)))
    # triple: dwarf + massive WD, dwarf + NS
    for lab,md in(('WD 1.3 + equal dwarf',1.3),('NS 2.2',2.2)):
        s=np.r_[1e-9,np.linspace(.08,m1,300)] if 'dwarf' in lab else np.array([1e-9]);L=np.where(s<.01,0,F(s));k=(md+s)/(m1+md+s)-L/(F(m1)+L);ff=k**3*(m1+md+s);j=ff.argmax();print('   ',lab,ff[j].round(3),'star',s[j].round(2))
