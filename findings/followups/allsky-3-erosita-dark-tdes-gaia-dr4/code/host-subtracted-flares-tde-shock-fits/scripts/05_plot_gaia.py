import sys, numpy as np
from astropy.table import Table
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts'); from targets import TARGETS
T = Table.read('out/gaia_hostsub.ecsv')
fig, ax = plt.subplots(3, 2, figsize=(14, 11), constrained_layout=True, gridspec_kw=dict(width_ratios=[2, 1]))
for i, (k, t) in enumerate(TARGETS.items()):
    ylim = 1.6 * np.nanmax(T[(T['target'] == k) & (T['band'] == 'G')]['diff_ujy'])
    gG = T[(T['target'] == k) & (T['band'] == 'G')]
    for b, c in [('G', 'k'), ('BP', 'C0'), ('RP', 'C3')]:
        s = T[(T['target'] == k) & (T['band'] == b)]
        if b == 'G':
            bad = np.zeros(len(s), bool)
        else:   # same BP/RP outlier rule as 07_mosfit_events.py
            bad = np.array([not len(m := gG[np.abs(gG['mjd'] - r['mjd']) < 0.05]) or
                            abs(r['diff_ujy'] - m['diff_ujy'][0]) > 4 * r['diff_err_ujy'] + abs(m['diff_ujy'][0]) for r in s])
        for a in ax[i]:
            a.errorbar(s['mjd'][~bad], s['diff_ujy'][~bad], s['diff_err_ujy'][~bad], fmt='o', ms=3, color=c, label=b, alpha=0.8)
            if bad.any():
                yy = np.clip(np.array(s['diff_ujy'][bad], float), -2 * ylim, 2 * ylim)
                a.plot(s['mjd'][bad], yy, 'o', mfc='none', mec=c, ms=5, alpha=0.6,
                       label=f'{b} outlier (not fitted)' if a is ax[i, 0] else None)
    ax[i, 0].axvline(t['mjd_xray'], color='m', ls='--', label='eROSITA X-ray peak')
    ax[i, 0].axhline(0, color='0.5', lw=0.5); ax[i, 1].axhline(0, color='0.5', lw=0.5)
    fl = T[(T['target'] == k) & T['in_flare_window']]
    ax[i, 1].set_xlim(fl['mjd'].min() - 80, fl['mjd'].max() + 80)
    ax[i, 0].set_title(f"{t['name']}: host-subtracted Gaia DR4 (AB µJy)", loc='left'); ax[i, 1].set_title('flare zoom')
    ax[i, 0].legend(fontsize=7, ncol=2); ax[i, 0].set_ylabel('F_ν [µJy]')
    for a in ax[i]: a.set_xlabel('MJD'); a.set_ylim(-1.0 * ylim, 2.1 * ylim)
fig.savefig('out/gaia_hostsub_lc.png', dpi=110)
for k in TARGETS:
    s = T[(T['target'] == k) & T['in_flare_window']]
    print(k)
    for r in s[np.argsort(s['mjd'])]: print(f"  {r['mjd']:8.1f} {r['band']:2s} {r['diff_ujy']:7.2f} +/- {r['diff_err_ujy']:5.2f} uJy  (host {r['host_es']:.0f} e/s, ipd {r['ipd_code']})")
