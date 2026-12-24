"""Cooling of very massive white dwarfs. GR ONe-core curves were read from the vector figure age.eps of Althaus et al. 2022 (arXiv:2208.14144);
Camisassa et al. 2019 Table 1 (ONe cores, H-rich) for 1.10-1.29 Msun; Montreal CO-core tables for light."""
import json,numpy as np
from scipy.interpolate import interp1d
_o=json.load(open('althaus2022_age_curves.json'));_low=_o[10:15];_M=[1.369,1.35,1.33,1.31,1.29]
GR={}
for m,(c,s) in zip(_M,_low):
    s=np.array(s,float);GR[m]=((s[:,0]-2160)/3900,-4+(s[:,1]-3225)/2369.7)
RGR={1.29:2608.86,1.31:2326.17,1.33:2004.60,1.35:1542.51,1.369:1051.16}   # km at 10,000 K, Althaus+2022 Table 1
def age(m,logL):t,l=GR[m];i=np.argsort(l,kind='stable');return float(np.interp(logL,l[i],t[i]))   # Gyr, ONe core, GR; below logL=-4.5 returns the last age (a lower limit)
def mt(m):
    s=f'mod/Table_Mass_{m:.2f}' if m!=1.334 else 'mod/Table_Mass_1.334'
    L=open(s).read().split('\n');o=[];blk=0
    for l in L:
        if 'grid' in l: blk+=1
        w=l.split()
        if blk==1 and w and w[0].replace('.','').isdigit() and len(w)>40:o.append([float(x) for x in w])
    h=[l for l in L if 'Teff' in l][0].split();return h,np.array(o)
HC='T g Mbol BC U B V R I J2 H2 K2 YM JM HM KM W1 W2 W3 W4 S1 S2 S3 S4 u g_ r i z pg pr pi pz py G2 BP2 RP2 G BP RP FUV NUV su sv sg sr si sz Age'.split()
# Camisassa+2019 Table 1 ONe-core H-rich cooling times (Gyr) at log L
CL=np.array([-2,-3,-3.5,-4,-4.5,-5]);CM=[1.10,1.16,1.23,1.29];CT=np.array([[.274,1.318,2.236,3.625,6.203,8.225],[.290,1.310,2.173,3.427,5.390,7.213],[.356,1.320,2.043,2.999,4.132,5.467],[.437,1.185,1.692,2.265,2.876,3.594]])

if __name__=='__main__':
    for m in _M:print(m,[round(age(m,x),2) for x in(-2,-3,-3.5,-4,-4.45)])
