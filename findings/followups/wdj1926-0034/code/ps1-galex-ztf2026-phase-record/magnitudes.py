"""Absolute PS1-system magnitudes from my own forced fluxes: zero point per band from field stars, star corrected for phase."""
import numpy as np,pandas as pd,json,warnings;warnings.simplefilter('ignore')
import oc2,ps1t;from tim import T0
SID=4263267933419173376;c=np.array(json.load(open('ocfit.json'))['4']['coef']);q=np.array(json.load(open('shape.json'))['joint']['q'])
PH=lambda t:oc2.REF(t)-np.polyval(c,t/1000)
def mod(t):
    p=2*np.pi*PH(t);return q@np.array([np.cos(p),np.sin(p),np.cos(2*p),np.sin(2*p)])
C=pd.read_csv('raw_ps1wide.txt');G=pd.read_csv('gaia_list.csv');G=G[G.gmag<19]
from scipy.spatial import cKDTree
t=cKDTree(np.c_[C.raMean,C.decMean]);D,I=t.query(np.c_[G.ra,G.dec]);G=G[D*3600<.5].assign(j=I[D*3600<.5]);
for b in 'griz': G[b]=C[b+'MeanPSFMag'].values[G.j]
G=G.replace(-999,np.nan).set_index('source_id')
def run(f,bandmap,tcol,tag):
    A=pd.read_csv(f)
    for bb,b in bandmap.items():
        g=A[(A.band==bb)&(A.flux>0)&(A.fwhm<(1.7 if tag=='PS1' else 2.6))];s=g[(g.sid!=SID)&(g.g>15)&(g.g<18)&(g.err/g.flux<.05)&(g['cov']>.95)]
        m=-2.5*np.log10(s.flux)-s.sid.map(G[b]);col=s.sid.map(G.g-G.r);ok=np.isfinite(m)&np.isfinite(col);s=s[ok].assign(m=m[ok],col=col[ok])
        z=s.groupby('file').m.median();r=s.m-s.file.map(z);k=np.polyfit(s.col,r,1);per=r.groupby(s.sid).median()
        T=g[g.sid==SID].set_index('file');T['m']=-2.5*np.log10(T.flux)-z;tt=T.index.map(tcol).values.astype(float)
        f0=10**(-.4*T.m)/(1+mod(tt-T0));w=1/((.921*T.err/T.flux)**2+.04**2);ok=np.isfinite(f0*w)&(abs(f0/np.nanmedian(f0)-1)<.8);f0,w=f0[ok],w[ok]
        F=np.average(f0,weights=w);sd=f0.std()/F;print(tag,b,'n',len(f0),'mag %.3f +- %.3f'%(-2.5*np.log10(F),1.086*sd/np.sqrt(len(f0))),'scatter %.3f'%(1.086*sd),'star zp scatter %.3f'%per.std(),'colour slope %.3f => at g-r=-0.3: %.3f'%(k[0],np.polyval(k,-.3)))
P=pd.read_csv('ps1_epochs.csv');w=pd.read_csv('raw_ps1warp.txt',sep=r'\s+')
A=pd.read_csv('phot_warps.csv').drop_duplicates('file');A['t']=A.mjd+A.exp/2/86400;bj=[P.bjd_tai.values[np.abs(P.t.values-t).argmin()]+(t-P.t.values[np.abs(P.t.values-t).argmin()]) for t in A.t]
run('phot_warps.csv',dict(zip('griz','griz')),dict(zip(A.file,bj)),'PS1')
Z=pd.read_csv('phot_ztfim.csv').drop_duplicates('file')
from astropy.time import Time;from astropy.coordinates import SkyCoord,EarthLocation
L=EarthLocation.from_geodetic(-116.8650,33.3563,1712);tt=Time(Z.mjd.values+Z.exp.values/2/86400,format='mjd',scale='utc',location=L);bj=(tt.tdb+tt.light_travel_time(SkyCoord(291.70128,-.5682,unit='deg'))).jd
run('phot_ztfim.csv',{'zg':'g','zr':'r','zi':'i'},dict(zip(Z.file,bj)),'ZTF')
