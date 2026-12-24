"""Evidence table, derived quantities, prior reweighting and radio cross-check from the saved nested samples."""
import json,glob,os,sys,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import models as m, radio as R
FD=os.path.join(m.ROOT,'out','fits'); MS=1.98841e33
def q(x,w,p=(.16,.5,.84)): i=np.argsort(x); c=np.cumsum(w[i]); return [float(np.interp(a,c/c[-1],x[i])) for a in p]
def load(n):
    d=np.load(f'{FD}/{n}.npz',allow_pickle=True); return {k:d['samples'][:,i] for i,k in enumerate(d['names'])},d['w'],json.load(open(f'{FD}/{n}.json'))
def derived(S):
    D={'z':S['z'],'t0':S['t0'],'A_V':S['av'],'sys':np.exp(S['lnsys'])}; z=S['z']
    if 'mejecta' in S:
        D['M_ej']=S['mejecta']; D['v_ej']=S['vejecta']; D['E_K_1e51']=.3*S['mejecta']*MS*(S['vejecta']*1e5)**2/1e51   # MOSFiT csm convention, homologous uniform sphere
    if 'fnickel' in S: D['M_Ni']=S['mejecta']*S['fnickel']; D['f_Ni']=S['fnickel']
    if 'Pspin' in S: D['E_rot_1e51']=2.6e52/S['Pspin']**2/1e51; D['P_ms']=S['Pspin']; D['B_14']=S['Bfield']
    for k in ('mcsm','rho','r0','bhmass','starmass','b','efficiency','Tviscous','lphoto','Rph0','temperature','cutoff_wavelength','kappagamma'):
        if k in S: D[k]=S[k]
    return D
def radio_need(z,t0):
    e=RAD['epochs']['SB82358']; g=np.linspace(.004,1.2,400); r=[R.phys(e['Sp'],e['vp'],a,1.) for a in g]
    Rr=np.interp(z,g,[x['R'] for x in r]); E=np.interp(z,g,[x['E'] for x in r]); L=np.interp(z,g,[x['L'] for x in r])
    return Rr/((e['mjd']-t0)*86400/(1+z)*R.c),E,L
RAD=json.load(open(os.path.join(m.ROOT,'out','radio.json')))
if __name__=='__main__':
    names=sys.argv[1:] or [os.path.basename(f)[:-5] for f in sorted(glob.glob(FD+'/*.json'))]; out={}
    for n in names:
        S,w,s=load(n); D=derived(S); beta,E,L=radio_need(S['z'],S['t0']); D.update(radio_beta=beta,radio_logE=np.log10(E),radio_logL=np.log10(L))
        o=dict(logz=s['logz'],logzerr=s['logzerr'],n=s['n'],maxlogl=s['maxlogl'],chi2=s['chi2_5pct'],ess=s['ess'],prior_ok=s['prior_ok'],par={k:q(v,w) for k,v in D.items()},z95=q(S['z'],w,(.025,.975)))
        p0,_=m.zpdf(s['job'].get('zprior','host')); 
        for k in ('host','hostN','photoz','flat'):
            p1,_=m.zpdf(k); u=np.interp(S['z'],m.ZG,p1)/np.interp(S['z'],m.ZG,p0); W=w*u; o['rw_'+k]=dict(logz=s['logz']+float(np.log(W.sum())),ess=float(W.sum()**2/(W**2).sum()),z=q(S['z'],W))
        a=.5; b=1.5; nrm=lambda t:t*(1-np.exp(-3/t)); u=np.exp(-S['av']/b+S['av']/a)*nrm(a)/nrm(b); W=w*u; o['rw_av1.5']=dict(logz=s['logz']+float(np.log(W.sum())),ess=float(W.sum()**2/(W**2).sum()),z=q(S['z'],W))
        out[n]=o
        print(f"\n== {n} N={s['n']} lnZ {s['logz']:.2f}±{s['logzerr']:.2f} maxlnL {s['maxlogl']:.2f} chi2(5%) {s['chi2_5pct']:.1f} ESS {s['ess']:.0f}")
        print('  '+'; '.join(f'{k} {v[1]:.3g} [{v[0]:.3g},{v[2]:.3g}]' for k,v in o['par'].items())); print('   z95',np.round(o['z95'],3),{k[3:]:(round(v['logz'],2),round(v['ess']),round(v['z'][1],3)) for k,v in o.items() if k.startswith('rw_')})
    json.dump(out,open(os.path.join(m.ROOT,'out',f"analysis{'_'+names[0].split('_')[0] if len(sys.argv)>1 else ''}.json"),'w'),indent=1)
