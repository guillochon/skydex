"""Raw (not host-subtracted) Gaia DR4 epoch light curves of the three hosts, in AB µJy."""
import sys, numpy as np
from astropy.table import Table
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts'); from targets import TARGETS
T = Table.read('out/gaia_hostsub.ecsv')
fig, ax = plt.subplots(3, 3, figsize=(15, 10), constrained_layout=True, sharex='row')
for i, (k, t) in enumerate(TARGETS.items()):
    for j, (b, c) in enumerate([('G', 'k'), ('BP', 'C0'), ('RP', 'C3')]):
        a = ax[i, j]; s = T[(T['target'] == k) & (T['band'] == b)]
        conv = s['diff_ujy'] / s['diff_es']            # e/s -> AB µJy for this band
        f = s['flux_es'] * conv; e = s['diff_err_ujy']  # (flux error incl. host-model term; upper bound on raw error)
        host = s['host_es'] * conv
        lo, hi = np.percentile(f, [2, 98]); pad = 0.35 * (hi - lo); ylo, yhi = lo - pad, hi + pad
        if b == 'G': ylo, yhi = 0, f.max() * 1.1
        inw = np.asarray(s['in_flare_window'], bool)
        if inw.any(): a.axvspan(s['mjd'][inw].min(), s['mjd'][inw].max(), color='gold', alpha=0.15, label='flare window')
        o = np.argsort(s['mjd']); a.plot(s['mjd'][o], host[o], color='0.6', lw=0.8, label='host model (scan-angle)')
        clip = (f > yhi) | (f < ylo)
        a.errorbar(s['mjd'][~clip], f[~clip], e[~clip], fmt='o', ms=3, color=c, label=f'Gaia {b} (raw)')
        if clip.any():
            a.plot(s['mjd'][clip], np.clip(f[clip], ylo, yhi) * np.where(f[clip] > yhi, 0.985, 1), '^' , color=c, mfc='none', ms=7,
                   label=f'{clip.sum()} off-scale (e.g. {f[clip].max():.0f})')
        a.axvline(t['mjd_xray'], color='m', ls='--', label='eROSITA X-ray peak')
        a.set_ylim(ylo, yhi); a.set_xlabel('MJD')
        a.set_title(f"{t['name'].split()[0]} {t['name'].split()[1]} — {b}" if j == 0 else b, loc='left')
        if j == 0: a.set_ylabel('Gaia DR4 flux [µJy, AB]')
        a.legend(fontsize=7, loc='upper left')
fig.suptitle('Raw Gaia DR4 epoch photometry (host + transient, not host-subtracted)')
fig.savefig('out/gaia_raw_lc.png', dpi=110)
