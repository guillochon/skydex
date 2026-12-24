"""Recomputes the headline numbers from the attached tables; needs only numpy, scipy and astropy (not MOSFiT)."""
import csv,json,os,sys,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
S=json.load(open('out/summary.json')); B=list(csv.DictReader(open('out/best_model.csv'))); base={'ac':2.,'ao':3.}
print('chi2 of the best fits, 121 points, 5% model error (saved / recomputed); ln evidence relative to nickel')
for k,v in S['models'].items():
    r=[x for x in B if x['model']==k]; f,e,y,m=(np.array([float(x[c]) for x in r]) for c in ('flux','err','model_flux_with_zero_level','model_flux'))
    c=float((((f-y)**2)/(e**2+(.05*m)**2)).sum()+sum((o/base[b])**2 for b,o in v['atlas_zero_level_uJy'].items())); assert abs(c-v['chi2'])<.3,(k,c,v['chi2'])
    print(f"  {k:10s} {v['chi2']:6.1f} / {c:6.1f}   {v['dlnZ']}  importance sampling {v['dlnZ_importance']}")
print('same comparison for simulated events:'); [print('  true model',t,S['injected'][t]) for t in ('ni','csm_shell','tde')]
import radio as R
for z in (.05,.1,.15,.2,.3):
    e=R.out['SB82358']; p=R.phys(e['Sp'],e['vp'],z,e['mjd']-R.T0); print(f"radio at z={z}: radius {p['R']:.1e} cm, mean speed {p['beta_mean']:.2f}c, energy {p['E']:.1e} erg, L {p['L']:.1e} erg/s/Hz")
BB=json.load(open('out/bbody.json'))['59290.5']['z']; print('photosphere at 17 March 2021:',{z:f"{v['T'][0]:.0f} K, {v['v'][0]:.0f} km/s, {v['L'][0]:.1e} erg/s" for z,v in BB.items()})
