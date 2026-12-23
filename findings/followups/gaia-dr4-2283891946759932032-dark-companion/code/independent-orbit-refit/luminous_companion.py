"""Largest photocentre mass function a luminous main-sequence companion (single or close equal pair, or star + dark WD/NS) can give."""
import numpy as np,pandas as pd,requests,io
M=np.array([1.25,1.1,1.0,.95,.87,.78,.73,.68,.63,.57,.50,.40,.30,.20,.12,.08]);G=np.array([3.6,4.2,4.7,5.0,5.6,6.1,6.5,7.0,7.5,8.2,8.9,9.9,11.,12.4,14.5,17.])
mg=lambda m:np.interp(-np.asarray(m),-M,G);F=lambda m:10**(-.4*mg(m))
m1=.92
for lab,n in(('single star',1),('close equal pair',2)):
    m=np.linspace(.1,m1,300);k=n*m/(m1+n*m)-n*F(m)/(F(m1)+n*F(m));f=k**3*(m1+n*m)
    j=f.argmax();print(lab,'max f',f[j].round(3),'at each',m[j].round(2),'factor',k[j].round(3))
# the needed value
for n in('gaia','all'):
    s=np.load(f'post_{n}.npz')['s'].reshape(-1,9);p=s[:,7];
    from importlib import import_module
    from orbit_model import m1_of
    M1=m1_of(p);M2=np.exp(s[:,3]);f=M2**3/(M1+M2)**2;print(n,'f 2.5/16/50/84/97.5',np.percentile(f,[2.5,16,50,84,97.5]).round(2),'P(M2>2.2,2.8,4.4,5)',[(M2>x).mean().round(4) for x in(2.2,2.8,4.4,5)])
# infrared colour test
l=pd.read_csv('locus.csv')
q=lambda c,cols:requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params=[('-source',c),('-c','330.6277 +77.0247'),('-c.rd','.6'),('-out.max','100000')]+[('-out',k) for k in cols.split(',')],timeout=35).text
def rd(t):
    L=[x for x in t.splitlines() if x and x[0]!='#'];return pd.DataFrame([x.split('\t') for x in L[3:]],columns=L[0].split('\t')).apply(pd.to_numeric,errors='coerce')
from scipy.spatial import cKDTree
xy=lambda a,d:np.column_stack([(a-330.6277)*np.cos(np.radians(d))*3600,(d-77.0247)*3600])
for c,cols,names in(('II/246/out','RAJ2000,DEJ2000,Jmag,Hmag,Kmag',['Jmag','Hmag','Kmag']),('II/365/catwise','RA_ICRS,DE_ICRS,W1mproPM,W2mproPM',['W1mproPM','W2mproPM']),('II/349/ps1','RAJ2000,DEJ2000,gmag,rmag,imag,zmag,ymag',['gmag','rmag','imag','zmag','ymag'])):
    try:
        t=rd(q(c,cols));t=t.dropna(subset=list(t.columns[:2]));d,i=cKDTree(xy(t.iloc[:,0].values,t.iloc[:,1].values)).query(xy(l.ra.values,l.dec.values));
        for n in names:l[n]=np.where(d<1.,t[n].values[i],np.nan)
        print(c,len(t),(d<1).sum())
    except Exception as e:print(c,repr(e)[:200])
l.to_csv('locus_ir.csv',index=False)
tg=dict(gmag=19.3406,rmag=18.0496,imag=17.3210,zmag=16.9412,ymag=16.7083,Jmag=15.519,Hmag=14.893,Kmag=14.590,W1mproPM=14.586,W2mproPM=14.567)
z=l.parallax-l.tentative_parallax_bias.fillna(-.04);MA=l.phot_g_mean_mag+5*np.log10(z)-10
s=l[(abs(l.bp_rp-2.094)<.1)&(MA>5.3)&(1/z).between(.6,2.5)&(l.phot_g_mean_mag>16)]
for n,v in tg.items():
    if n in s:
        c=(s.phot_g_mean_mag-s[n])-(0)*0;b=np.polyfit(s.bp_rp[c.notna()],c.dropna(),1);r=c-np.polyval(b,s.bp_rp);r=r.dropna();print(n,'target G-m minus locus %.3f'%(17.938-v-np.polyval(b,2.094)),'field sd %.3f'%(1.48*np.median(abs(r-r.median()))),len(r))
