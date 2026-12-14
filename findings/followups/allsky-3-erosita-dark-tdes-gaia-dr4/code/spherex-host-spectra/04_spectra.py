"""Combine per-frame SPHEREx forced photometry into binned host spectra; compare to CatWISE; check variability."""
import sys, numpy as np
from astropy.table import Table
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import os
from pathlib import Path
BASE = Path(__file__).resolve().parent                      # committed inputs/outputs live here
WORK = Path(os.environ.get('SPHEREX_WORK', BASE / 'work'))  # downloaded cutouts (~260 MB, not committed)
sys.path.insert(0, str(BASE)); from targets import TARGETS

# SPHEREx bands: (lam_min, lam_max, R)
BANDS = [(0.75, 1.09, 39), (1.10, 1.62, 41), (1.63, 2.41, 41), (2.42, 3.82, 35), (3.83, 4.41, 112), (4.42, 5.00, 128)]
def bin_edges():
    edges = []
    for lo, hi, R in BANDS:
        n = int(np.round(np.log(hi / lo) * R))
        e = list(np.geomspace(lo, hi, n + 1))
        edges.append(e)
    return edges

def wmean_clip(f, e, nsig=3, it=5):
    m = np.isfinite(f) & np.isfinite(e) & (e > 0)
    for _ in range(it):
        w = 1 / e[m] ** 2; mu = np.sum(w * f[m]) / np.sum(w)
        z = (f - mu) / e
        new = m & (np.abs(z) < nsig) | (m & False)
        new = np.isfinite(f) & (e > 0) & (np.abs(z) < nsig)
        if new.sum() == m.sum(): break
        m = new
    w = 1 / e[m] ** 2; mu = np.sum(w * f[m]) / np.sum(w); err = 1 / np.sqrt(np.sum(w))
    chi2r = np.sum(((f[m] - mu) / e[m]) ** 2) / max(m.sum() - 1, 1)
    return mu, err * np.sqrt(max(chi2r, 1)), int(m.sum()), chi2r

ab = lambda ujy: 23.9 - 2.5 * np.log10(ujy)
fig, axes = plt.subplots(3, 1, figsize=(9, 11), constrained_layout=True)
for ax, (k, t) in zip(axes, TARGETS.items()):
    p = Table.read(f'{BASE}/phot_{k}.csv')
    p = p[np.isfinite(p['flux_ujy']) & (p['err_ujy'] > 0) & (p['chi2r'] < 5)]
    # inflate per-frame errors by sqrt(chi2r) of the fit
    e = p['err_ujy'] * np.sqrt(np.maximum(p['chi2r'], 1))
    rows = []
    for band in bin_edges():
        for lo, hi in zip(band[:-1], band[1:]):
            s = (p['lam'] >= lo) & (p['lam'] < hi)
            if s.sum() < 2: continue
            mu, err, n, c2 = wmean_clip(np.array(p['flux_ujy'][s]), np.array(e[s]))
            rows.append(dict(lam_um=np.sqrt(lo * hi), lam_lo=lo, lam_hi=hi, flux_ujy=mu, err_ujy=err, n=n, chi2r=c2,
                             lam_rest_um=np.sqrt(lo * hi) / (1 + t['z'])))
    sp = Table(rows); sp.write(f'{BASE}/spectrum_{k}.csv', overwrite=True)
    # CatWISE host-blend photometry (Vega -> AB: W1 +2.699, W2 +3.339)
    nb = Table.read(f'{BASE}/neighbours_{k}.csv'); hb = np.array(nb['in_host_blend']).astype(str) == 'True'
    w1 = np.sum(10 ** (-0.4 * (nb['w1mpro'][hb] + 2.699 - 23.9))); w2 = np.sum(10 ** (-0.4 * (nb['w2mpro'][hb] + 3.339 - 23.9)))
    ax.errorbar(p['lam'], p['flux_ujy'], e, fmt='.', color='0.8', ms=2, lw=0.5, zorder=0, label=f'single frames (N={len(p)})')
    ax.errorbar(sp['lam_um'], sp['flux_ujy'], sp['err_ujy'], xerr=[sp['lam_um'] - sp['lam_lo'], sp['lam_hi'] - sp['lam_um']],
                fmt='o', color='C0', ms=4, label='SPHEREx binned (R~35-130)')
    ax.plot([3.37, 4.62], [w1, w2], 's', color='C3', ms=8, label='CatWISE2020 W1/W2 (host blend)')
    top = ax.secondary_xaxis('top', functions=(lambda x: x / (1 + t['z']), lambda x: x * (1 + t['z'])))
    top.set_xlabel('rest wavelength [µm]')
    for name, lr in [('Paα', 1.8751), ('Paβ', 1.2818), ('PAH 3.3', 3.29), ('Brα', 4.0523), ('1.6µm H⁻ bump', 1.6)]:
        ax.axvline(lr * (1 + t['z']), color='C2', ls=':', lw=0.8); ax.text(lr * (1 + t['z']), 1.02, name, transform=ax.get_xaxis_transform(), fontsize=7, rotation=90, va='bottom', color='C2')
    good = sp['err_ujy'] > 0
    lo_y = np.nanpercentile(sp['flux_ujy'] - 2 * sp['err_ujy'], 2); hi_y = np.nanpercentile(sp['flux_ujy'] + 2 * sp['err_ujy'], 98)
    ax.set_ylim(min(lo_y, 0) * 1.1, max(hi_y, w1) * 1.3)
    ax.set_xlim(0.7, 5.05); ax.axhline(0, color='k', lw=0.5)
    ax.set_ylabel('F_ν [µJy]'); ax.set_xlabel('observed wavelength [µm]')
    ax.set_title(f"{t['name']}  (z={t['z']})", loc='left', fontsize=10)
    ax.legend(fontsize=7, loc='upper right')
    print(k, 'frames used', len(p), 'bins', len(sp), 'median S/N per bin', np.nanmedian(sp['flux_ujy'] / sp['err_ujy']).round(1))
    for b0, b1 in [(0.75, 1.1), (1.1, 1.62), (1.63, 2.41), (2.42, 3.82), (3.83, 5.0)]:
        s = (sp['lam_um'] >= b0) & (sp['lam_um'] < b1)
        w = 1 / sp['err_ujy'][s] ** 2
        print(f'   {b0:.2f}-{b1:.2f} um: <F> = {np.sum(w*sp["flux_ujy"][s])/np.sum(w):7.1f} +/- {1/np.sqrt(np.sum(w)):5.1f} uJy')
    print(f'   CatWISE blend W1 = {w1:.0f} uJy, W2 = {w2:.0f} uJy')
fig.savefig(BASE / 'spherex_host_spectra.png', dpi=150)
