"""Compare the ZTF light curve with supernova templates and with constant-temperature hot blackbodies."""
import numpy as np,pandas as pd,sncosmo,warnings,sys;warnings.filterwarnings('ignore')
from astropy.table import Table
from astropy.cosmology import FlatLambdaCDM
C=FlatLambdaCDM(H0=70,Om0=.3)
d=pd.read_csv('raw/ztf_diff.csv');d=d[(d.mjd>58840)&(d.mjd<58900)&d.f.isin(['zg','zr'])]
R=[(t,{'zg':'ztfg','zr':'ztfr'}[f],y,np.hypot(e,.03*abs(y))) for t,f,y,e in zip(d.mjd,d.f,d.uJy,d.e)]
R+=[(58872.1545,'ztfg',46.2,9.),(58875.1317,'ztfg',67.,7.6)]   # two ALeRCE alert magnitudes, images not served
T=Table(rows=R,names=('time','band','flux','fluxerr'));T['zp']=23.9;T['zpsys']='ab';T.sort('time')
dust=sncosmo.F99Dust(3.1)
zs=np.arange(.03,.1001,.01);out=[]
def run(src,host=True):
    best=None
    for z in zs:
        try:
            m=sncosmo.Model(source=src,effects=[dust,sncosmo.F99Dust(3.1)],effect_names=['host','mw'],effect_frames=['rest','obs'])
            m.set(z=z,mwebv=.031);t0=58880;m.set(t0=t0)
            P=[p for p in m.param_names if p not in('z','mwebv','mwr_v','hostr_v')]
            b={'hostebv':(0,.6),'t0':(58868,58895)}
            if 'x1' in P:b.update(x1=(-3,3),c=(-.2,.6));P=[p for p in P if p!='hostebv']
            r,f=sncosmo.fit_lc(T,m,P,bounds=b,guess_z=False,guess_t0=False,modelcov=False)
            Mr=f.source_peakabsmag('bessellr','ab') if 0 else f.bandmag('ztfr','ab',np.arange(58865,58900)).min()-C.distmod(z).value
            q=(r.chisq,r.ndof,z,{p:round(float(f.get(p)),3) for p in P if p!='amplitude'},round(float(Mr),2))
            if best is None or q[0]<best[0]:best=q
        except Exception as e:err=str(e)[:80]
    return best or err
S=['salt2','hsiao','nugent-sn91bg','nugent-sn1bc','nugent-hyper','nugent-sn2p','nugent-sn2n']+[a for a in sys.argv[1:]]
extra=['snana-2004fe','snana-2004gq','snana-sdss004012','snana-2006fo','snana-sdss014475','snana-2006lc','snana-2007ms','snana-04d1la','snana-04d4jv','snana-2004gv','snana-2006ep','snana-2007y','snana-2004ib','snana-2005hm','snana-2006jo','snana-2007nc','v19-1994i-corr','v19-2004aw-corr','v19-2007gr-corr','v19-1998bw-corr','v19-2002ap-corr','v19-2009jf-corr','v19-2008d-corr','v19-1993j-corr','v19-2011fu-corr','v19-2013ge-corr','v19-2012ap-corr','v19-2009bb-corr','v19-2006aj-corr','v19-2007ru-corr']
if __name__=='__main__':
    print(T)
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as ex:
        for s,b in zip(S+extra,ex.map(run,S+extra)):print(s,b,flush=True)
    from astropy.modeling.physical_models import BlackBody
    import astropy.units as u
    # nightly colours
    for t in(58872.13,58875.11,58885.1,58892.13):
        q=T[abs(T['time']-t)<.1];f={}
        for b in('ztfg','ztfr'):
            w=q[q['band']==b];f[b]=((w['flux']/w['fluxerr']**2).sum()/(w['fluxerr']**-2.).sum(),(w['fluxerr']**-2.).sum()**-.5)
        g,r=f['ztfg'],f['ztfr'];col=-2.5*np.log10(g[0]/r[0])-.031*(3.3-2.3)*1.0;ec=1.086*np.hypot(g[1]/g[0],r[1]/r[0]);print(t,'g-r(MW corr) %.2f +- %.2f'%(col,ec))
        for z in(.06,):
            Tt=np.arange(3000,60000,100.);cc=[]
            for x in Tt:
                a,b=[float(BlackBody(x*u.K)(l*(1/(1+z))*u.AA).value) for l in(4753.,6370.)];cc.append(-2.5*np.log10(a/b))
            cc=np.array(cc);print('   T_bb',[float(Tt[abs(cc-v).argmin()]) for v in(col+ec,col,col-ec)])
