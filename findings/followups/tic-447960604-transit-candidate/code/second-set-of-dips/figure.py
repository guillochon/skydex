"""Six-panel figure and dip_windows.csv. Run after `dips.py fetch`: python figure.py [output.png]"""
import sys, csv, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from dips import A, B, light_curve, fit, model
fig, ax = plt.subplots(2, 3, figsize=(11, 5.8), sharex=True, sharey=True); LC = {s: light_curve(s) for s in {s for s, _ in A + B}}; rows = []
for row, (nm, E, c) in enumerate((('Published 109-day candidate', A, '#2a6fbb'), ('Second set of dips', B, '#c2541b'))):
    p = fit(LC, E)[0]
    for a, (s, _), t in zip(ax[row], E, p[3:]):
        b = LC[s]; m = abs(b[:, 0] - t) < .9; x, y = b[m, 0] - t, b[m, 1]; md = model(x, 0, *p[:3]); C = np.c_[np.ones(len(x)), x, x * x] * md[:, None]
        y = 1e3 * (y * md / (C @ np.linalg.lstsq(C, y, rcond=None)[0]) - 1); u = np.linspace(-.9, .9, 400)
        a.plot(24 * x, y, 'o', ms=3.5, color=c, alpha=.65); a.plot(24 * u, 1e3 * (model(u, 0, *p[:3]) - 1), color='#222', lw=1.4)
        a.set_title(f'{nm}, Sector {s}', fontsize=9.5); a.grid(alpha=.25); a.set_xlim(-21, 21); a.set_ylim(-20, 10); rows += [(nm, s, round(t + i, 5), round(24 * i, 3), round(j, 2)) for i, j in zip(x, y)]
for a in ax[1]: a.set_xlabel('Hours from mid-dip')
for a in ax[:, 0]: a.set_ylabel('Relative flux (ppt)')
fig.tight_layout(); fig.savefig(sys.argv[1] if len(sys.argv) > 1 else 'six_dips.png', dpi=110)
with open('dip_windows.csv', 'w', newline='') as f: w = csv.writer(f); w.writerow(('set', 'sector', 'btjd', 'hours', 'flux_ppt')); w.writerows(rows)
