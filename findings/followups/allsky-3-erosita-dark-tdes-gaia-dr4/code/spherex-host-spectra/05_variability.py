"""Per-frame flux relative to the time-averaged binned spectrum, grouped by survey season; also D3/D4 boundary check."""
import sys, numpy as np
from astropy.table import Table
import os
from pathlib import Path
BASE = Path(__file__).resolve().parent                      # committed inputs/outputs live here
WORK = Path(os.environ.get('SPHEREX_WORK', BASE / 'work'))  # downloaded cutouts (~260 MB, not committed)
sys.path.insert(0, str(BASE)); from targets import TARGETS
for k in TARGETS:
    p = Table.read(f'{BASE}/phot_{k}.csv'); p = p[(p['chi2r'] < 5) & (p['err_ujy'] > 0)]
    sp = Table.read(f'{BASE}/spectrum_{k}.csv')
    model = np.interp(p['lam'], sp['lam_um'], sp['flux_ujy'])
    e = p['err_ujy'] * np.sqrt(np.maximum(p['chi2r'], 1))
    r = p['flux_ujy'] / model; re = e / model
    print(k)
    seasons = np.floor((p['mjd'] - 60760) / 91.3)  # ~quarter-year groups
    for s in np.unique(seasons):
        m = (seasons == s) & (np.abs(r - 1) / re < 4)
        if m.sum() < 5: continue
        w = 1 / re[m] ** 2
        mu = np.sum(w * r[m]) / np.sum(w); err = 1 / np.sqrt(np.sum(w))
        print(f'   MJD {p["mjd"][m].min():.0f}-{p["mjd"][m].max():.0f}  N={m.sum():4d}  F/<F> = {mu:.3f} +/- {err:.3f}  ({", ".join(sorted(set(p["collection"][m])))})')
    lo = sp[(sp['lam_um'] > 2.25) & (sp['lam_um'] < 2.41)]; hi = sp[(sp['lam_um'] > 2.42) & (sp['lam_um'] < 2.6)]
    print(f'   D3 end (2.25-2.41um) {np.mean(lo["flux_ujy"]):.0f}  vs  D4 start (2.42-2.6um) {np.mean(hi["flux_ujy"]):.0f} uJy  ratio {np.mean(hi["flux_ujy"])/np.mean(lo["flux_ujy"]):.2f}')
