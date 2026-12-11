"""Figure for the DASCH eclipse search. Run after dasch_eclipses.py:  python make_figure.py <out.png>"""
import json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
res = json.load(open(os.path.join(HERE, 'results.json')))
pp = pd.read_csv(os.path.join(HERE, 'plate_phases.csv'))
sc = pd.read_csv(os.path.join(HERE, 'scan_target.csv'))
zr = np.loadtxt(os.path.join(HERE, 'random_phase_maxz.txt'))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'dasch_eclipses.png')

E = res['ephemeris']; H = res['window_half_d']; D = res['depth']
fig, ax = plt.subplots(2, 2, figsize=(11, 8))

a = ax[0, 0]
yr = 2000 + (pp.bjd - 2451545.0) / 365.25
a.scatter(yr, pp.rc, s=9, c='0.3')
a.axhline(0, c='0.6', lw=0.8)
a.set_ylim(-0.6, 0.6)
a.invert_yaxis()
a.set_xlabel('Year')
a.set_ylabel('DASCH offset from median (mag, fainter down)')
a.set_title(f'(a) {len(pp)} usable plates (limit $\\geq$ {res["lim_min"]} mag), scatter {res["sd_mag"]:.2f} mag',
            fontsize=10)

a = ax[0, 1]
for col, lab, mk in [('d_primary', 'primary', 'o'), ('d_secondary', 'secondary', 's')]:
    sel = np.abs(pp[col]) < 4
    a.errorbar(pp[col][sel], pp.rc[sel], xerr=pp.ephem_sigma_d[sel], fmt=mk, ms=4, alpha=0.8, label=lab,
               elinewidth=0.6)
a.axvspan(-H, H, color='orange', alpha=0.25, label=f'eclipse window $\\pm${H} d')
a.axhline(D['mean_in_window_diluted'], c='C3', ls='--', lw=1, label='expected mean depth, blended')
a.axhline(D['gaia_mean_in_window'], c='C3', ls=':', lw=1, label='expected mean depth, unblended')
a.axhline(0, c='0.6', lw=0.8)
a.set_xlim(-4, 4)
a.set_ylim(-0.6, 0.6)
a.invert_yaxis()
a.set_xlabel('Days from predicted mid-eclipse (parent P)', labelpad=1)
a.set_ylabel('DASCH offset (mag)')
a.set_title('(b) Plates near a predicted eclipse; bars = ephemeris $1\\sigma$', fontsize=10)
a.legend(fontsize=7, loc='lower center', ncol=2)

a = ax[1, 0]
a.plot(sc.P, sc.z, c='k', lw=0.8)
a.axhline(res['random_phase']['max_z_99'], c='C3', ls='--', lw=1, label='99% of random-phase maxima')
a.axvline(E['P'], c='C0', lw=0.8, label='parent P')
a.axvspan(E['P'] - E['sigma_P'], E['P'] + E['sigma_P'], color='C0', alpha=0.15, label='parent P $\\pm1\\sigma$')
a2 = a.twinx()
a2.step(sc.P, sc.n_in, c='0.6', lw=0.7, where='mid')
a2.set_ylabel('plates in eclipse windows', color='0.5')
a.set_xlabel('Trial period (d)')
a.set_ylabel('z of mean in-eclipse offset')
a.set_ylim(-5, 5)
a.set_title('(c) Period scan, $\\pm4\\sigma$ around the parent period', fontsize=10)
a.legend(fontsize=7, loc='upper left')

a = ax[1, 1]
inj = pd.DataFrame(res['injection']['rows'])
a.plot(inj.depth, inj.recovered, 'o-', c='k')
a.axvspan(D['mean_in_window_diluted'], D['gaia_mean_in_window'], color='C3', alpha=0.2,
          label='expected mean in-window depth')
a.set_ylim(-0.02, 1.02)
a.set_xlabel('Injected box depth in both eclipses (mag)')
a.set_ylabel('Fraction recovered')
a.set_title('(d) Injection test: recovered above the 99% threshold within $1\\sigma_P$', fontsize=10)
a.legend(fontsize=7, loc='upper left')

fig.suptitle('Gaia DR4 4072589080760933376: DASCH plates vs. the 99.34 d eclipse ephemeris', fontsize=12)
fig.tight_layout()
fig.savefig(out, dpi=130)
print('wrote', out)
