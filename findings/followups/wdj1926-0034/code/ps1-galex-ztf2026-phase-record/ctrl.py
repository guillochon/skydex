"""Controls: same phase model on field stars; robustness of the unsteadiness; ZTF colour; energetics; class distances."""
import numpy as np,pandas as pd,json,itertools,warnings;warnings.simplefilter('ignore')
import oc2,ps1t;from tim import T0
out={}
SID=4263267933419173376;c=np.array(json.load(open('ocfit.json'))['4']['coef']);PH=lambda t:oc2.REF(t)-np.polyval(c,t/1000)
def amp(t,y,e,ph):
    w=e**-2.;X=np.array([np.cos(2*np.pi*ph),np.sin(2*np.pi*ph)]);X=X-(X@w/w.sum())[:,None];y=y-w@y/w.sum();G=(X*w)@X.T;v=(X*w)@y;return np.array([G[0,0],G[0,1],G[1,1]]),v
def stars(f,tmap,fw):
    A=pd.read_csv(f);A=A[(A.flux>0)&(A.fwhm<fw)&(A['cov']>.95)];A['m']=-2.5*np.log10(A.flux);b=A.band+A.file.str.split('_').str[2] if 'ztf' in f else A.band;A['b']=b;z=A[(A.g>15)&(A.g<17.8)&(A.sid!=SID)]
    A['m']-=A.groupby(['b','sid']).m.transform('median')
    zz=A[(A.g>15)&(A.g<17.8)&(A.sid!=SID)].groupby('file').m.median();A['m']-=A.file.map(zz);A['t']=A.file.map(tmap);R={}
    for s,g in A[(A.g>16.5)|(A.sid==SID)].groupby('sid'):
        if len(g)<.7*(A.sid==SID).sum(): continue
        G=np.zeros((2,2));v=0
        for _,q in g.groupby('b'):
            if len(q)<4: continue
            y=10**(-.4*q.m)-1;k=abs(y)<.8;q=q[k];y=y[k];e=np.hypot(.92*q.err/q.flux,.03).values;a,u=amp(q.t.values,y.values,e,PH(q.t.values-T0));G+=np.array([[a[0],a[1]],[a[1],a[2]]]);v=v+u
        x=np.linalg.solve(G,v);R[s]=(np.hypot(*x),v@x,np.arctan2(x[1],x[0])/2/np.pi)
    return R
w=pd.read_csv('ps1_epochs.csv');A=pd.read_csv('phot_warps.csv').drop_duplicates('file');tt=A.mjd+A.exp/2/86400;i=[np.abs(w.t.values-x).argmin() for x in tt];tm=dict(zip(A.file,w.bjd_tai.values[i]+(tt.values-w.t.values[i])))
from astropy.time import Time;from astropy.coordinates import SkyCoord,EarthLocation
Z=pd.read_csv('phot_ztfim.csv').drop_duplicates('file');L=EarthLocation.from_geodetic(-116.865,33.3563,1712);x=Time(Z.mjd.values+Z.exp.values/2/86400,format='mjd',scale='utc',location=L);tz=dict(zip(Z.file,(x.tdb+x.light_travel_time(SkyCoord(291.70128,-.5682,unit='deg'))).jd))
for nm,f,t,fw in (('PS1','phot_warps.csv',tm,1.7),('ZTF','phot_ztfim.csv',tz,2.6)):
    R=stars(f,t,fw);a=R.pop(SID);o=np.array([r[0] for r in R.values()]);print(nm,'star amp %.3f dchi2 %.0f phase %.3f'%a,'| field stars',len(o),'median amp %.4f max %.4f'%(np.median(o),o.max()));out[nm]=dict(star=a,n=len(o),med=np.median(o),max=o.max())
# robustness of quadratic vs cubic with clock floor and free PS1 offset
D=pd.read_csv('oc_all.csv');X0=D.t.values/1000;p=D.phu.values
for floor,free,drop in ((.01,0,None),(.03,0,None),(.03,1,None),(.03,0,'PS1'),(.03,0,'Gaia'),(.03,0,'ATLAS')):
    m=(D.s!=drop).values;e=np.hypot(D.e.values,floor)[m];v={}
    for o in (2,3):
        X=np.vander(X0,o+1)[m]
        if free: X=np.c_[X,(D.s=='PS1').values[m]*1.]
        best=1e9
        for j in np.r_[0,np.geomspace(.003,.4,60)]:
            W=1/(e**2+j*j);q=np.linalg.solve((X.T*W)@X,(X.T*W)@p[m]);r=p[m]-X@q;L=(r*r*W+np.log(2*np.pi/W)).sum()+(X.shape[1]+1)*np.log(m.sum())
            if L<best: best=L;b=(q,j)
        v[o]=best;fd=.7473-2*b[0][o-2]
        if o==3: fdd=-6*b[0][0]
        else: fq=fd
    print('clock floor',floor,'PS1 offset free',free,'without',drop,'dBIC(quad-cubic) %.1f'%(v[2]-v[3]),'steady fd %.3f'%fq,'fddot %.3f e-9'%fdd);out[f'rob{floor}{free}{drop}']=[v[2]-v[3],fq,fdd]
# ZTF light-curve colour
q=pd.read_csv('raw_ztf.txt');q=q[q.catflags==0];M=q.groupby('filtercode')[['mag','clrcoeff']].median();print(M);g,r,cg,cr=M.mag.zg,M.mag.zr,M.clrcoeff.zg,M.clrcoeff.zr;print('g-r in PS1 system: %.3f (instrumental %.3f)'%((g-r)/(1-(cg-cr)),g-r))
# energetics of an accreting spinner
G,Ms,Rs=6.674e-8,1.989e33,6.957e10;fd=.556e-6/86400**2;P=298.31
for Mw,R,k in ((.6,.0125,.21),(.8,.0101,.20),(1.0,.0079,.18),(1.2,.0055,.15)):
    I=k*Mw*Ms*(R*Rs)**2;rc=(G*Mw*Ms*P*P/4/np.pi**2)**(1/3);md=2*np.pi*I*fd/np.sqrt(G*Mw*Ms*rc);Lx=G*Mw*Ms*md*(1/(R*Rs)-1/rc);print('spinner M %.1f I %.2e Mdot_min %.1e Msun/yr L_min %.1e; spin-up power I w wdot %.1e'%(Mw,I,md*3.156e7/Ms,Lx,4*np.pi**2*I*fd/P))
print('fd Hz/s',fd,'Pdot',.556e-6/289.631**2,'Pdot/P per yr',.556e-6/289.631*365.25)
json.dump(out,open('ctrl.json','w'),default=float,indent=1)
