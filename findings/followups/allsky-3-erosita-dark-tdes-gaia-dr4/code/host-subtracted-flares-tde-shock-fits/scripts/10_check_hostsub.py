"""Checks of the Gaia DR4 host subtraction (04_gaia_hostsub.py).

1. Alternative host models for the quiescent G transits: constant; 2psi (adopted); 2psi + linear time;
   1psi + 2psi; constant + linear time. Chi2 / BIC per model, and the 2psi amplitude and its significance.
2. Predicted 2psi modulation from the host shape: an elliptical Sersic profile (LS DR10 Tractor shape, deconvolved),
   blurred by a Gaia-like PSF, summed in a 0.71" (AL) x 2.12" (AC) window rotating with the scan angle.
   Amplitude and the scan angle of maximum, compared with the fit.
3. Quiescent residuals before vs after the flare.
4. How much the host-subtracted flare fluxes change between host models.
5. Gaia G vs the CFHT/DECam difference fluxes at (nearly) the same epochs.
"""
import sys, json, numpy as np
from astropy.table import Table
from scipy.special import gammaincinv
sys.path.insert(0, 'scripts'); from targets import TARGETS
import importlib.util as iu
spec = iu.spec_from_file_location('hs', 'scripts/04_gaia_hostsub.py')
filled = lambda c: np.ma.filled(np.ma.asarray(c, dtype=float), np.nan)

T = Table.read('out/gaia_hostsub.ecsv')
tractor = json.load(open('data/lsdr10_tractor_near_hosts.json'))

def X_of(model, psi, t):
    p = np.radians(psi); tt = (t - 58000.0) / 1000.0
    cols = [np.ones_like(p)]
    if '1psi' in model: cols += [np.cos(p), np.sin(p)]
    if '2psi' in model: cols += [np.cos(2 * p), np.sin(2 * p)]
    if 'time' in model: cols += [tt]
    return np.vstack(cols).T

def fit(model, psi, t, f, e, m):
    """Weighted LSQ with the same extra-scatter term for every model (taken from the adopted fit)."""
    X = X_of(model, psi[m], t[m]); w = 1 / e[m]
    c, *_ = np.linalg.lstsq(X * w[:, None], f[m] * w, rcond=None)
    cov = np.linalg.inv((X * w[:, None]).T @ (X * w[:, None]))
    chi2 = np.sum(((f[m] - X @ c) * w) ** 2)
    return c, cov, chi2, chi2 + X.shape[1] * np.log(m.sum())

def predicted_modulation(re_as, n, q, pa_deg, al=0.71, ac=2.12, fwhm=0.18, pix=0.03, half=8.0):
    """Relative 2psi amplitude and psi of maximum window flux for a Sersic(re, n, q, PA E of N) host."""
    x = np.arange(-half, half + pix / 2, pix); X, Y = np.meshgrid(x, x)       # X = east, Y = north (arcsec)
    pa = np.radians(pa_deg)
    u = X * np.sin(pa) + Y * np.cos(pa); v = -X * np.cos(pa) + Y * np.sin(pa)   # u along the major axis
    r = np.sqrt(u ** 2 + (v / q) ** 2); bn = gammaincinv(2 * n, 0.5)
    img = np.exp(-bn * ((r / re_as) ** (1 / n) - 1))
    from scipy.ndimage import gaussian_filter
    img = gaussian_filter(img, fwhm / 2.3548 / pix)
    psis = np.arange(0, 180, 5.0); fl = []
    for ps in psis:   # AL direction at position angle psi (E of N); AC perpendicular
        a = np.radians(ps)
        al_c = X * np.sin(a) + Y * np.cos(a); ac_c = -X * np.cos(a) + Y * np.sin(a)
        fl.append(img[(np.abs(al_c) < al / 2) & (np.abs(ac_c) < ac / 2)].sum())
    fl = np.array(fl); A = np.vstack([np.ones_like(psis), np.cos(2 * np.radians(psis)), np.sin(2 * np.radians(psis))]).T
    c, *_ = np.linalg.lstsq(A, fl, rcond=None)
    return np.hypot(c[1], c[2]) / c[0], np.degrees(0.5 * np.arctan2(c[2], c[1])) % 180

def tractor_shape(k):
    s = tractor[k][0]; e1, e2 = float(s['shape_e1']), float(s['shape_e2']); e = np.hypot(e1, e2)
    q = (1 - e) / (1 + e)
    # Tractor e1/e2 position-angle convention: PA(E of N) = 180 - 0.5*atan2(e2, e1); this reproduces Gaia's own
    # de Vaucouleurs PA for J064449 (104 deg vs 103 deg), whereas +0.5*atan2 gives 77 deg.
    pa = (180 - 0.5 * np.degrees(np.arctan2(e2, e1))) % 180
    return float(s['shape_r']), float(s['sersic']), q, pa, s['type']

MODELS = ['const', '2psi', '2psi+time', '1psi+2psi', 'const+time']
report = {}
for k, t in TARGETS.items():
    print(f'\n===== {k}  ({t["name"]})')
    g = T[(T['target'] == k) & (T['band'] == 'G')]
    psi = np.array(g['psi'], float); mjd = np.array(g['mjd'], float); f = np.array(g['flux_es'], float)
    host0 = np.array(g['host_es'], float); d0 = np.array(g['diff_es'], float); de0 = np.array(g['diff_err_es'], float)
    q = ~np.asarray(g['in_flare_window'], bool)
    # per-point error used in the adopted fit: formal (+) sigma_sys; reconstruct sigma_sys from the stored errors
    ep = Table.read(f'data/{k}_gaia_dr4_epoch_psi.ecsv')
    fe_map = dict(zip(np.round(filled(ep['g_obs_time']) + 55197.0, 5), filled(ep['g_flux_error'])))
    fe = np.array([fe_map[np.round(x, 5)] for x in mjd])
    # robust clip of the quiescent set exactly as in the adopted fit: points with |resid| < 3.5 sigma
    hs = iu.module_from_spec(spec)
    c, cov, sys_, m = None, None, None, None
    import importlib
    src = open('scripts/04_gaia_hostsub.py', encoding='utf-8').read()
    ns = {}; exec(src.split('out_rows = []')[0], ns)       # import design()/robust_fit() without running the loop
    c, cov, sys_, m = ns['robust_fit'](psi, np.where(q, f, np.nan), fe)
    e = np.sqrt(fe ** 2 + sys_ ** 2)
    print(f'  quiescent G transits used: {m.sum()} (flare window excluded), sigma_sys = {sys_:.1f} e/s')
    res = {}
    for mod in MODELS:
        cc, cv, chi2, bic = fit(mod, psi, mjd, f, e, m)
        res[mod] = (cc, cv, chi2, bic)
    bic0 = res['2psi'][3]
    for mod in MODELS:
        cc, cv, chi2, bic = res[mod]
        extra = ''
        if '2psi' in mod:
            i = 1 + (2 if '1psi' in mod else 0)
            a1, a2 = cc[i], cc[i + 1]; amp = np.hypot(a1, a2)
            J = np.array([a1, a2]) / amp; sa = np.sqrt(J @ cv[i:i + 2, i:i + 2] @ J)
            extra = f'2psi amp {amp:5.1f} +/- {sa:.1f} e/s ({100 * amp / cc[0]:.0f}%, {amp / sa:.1f} sigma), psi_max {np.degrees(0.5 * np.arctan2(a2, a1)) % 180:5.1f} deg'
        if 'time' in mod:
            extra += f'  slope {cc[-1]:+.1f} +/- {np.sqrt(cv[-1, -1]):.1f} e/s per 1000 d'
        print(f'  {mod:11s} chi2 {chi2:6.1f} / {m.sum() - cc.size:2d} dof  dBIC vs 2psi {bic - bic0:+6.1f}  {extra}')
    # correlation of psi with time among quiescent points (the 2psi and time terms can trade off)
    rr = np.corrcoef(np.vstack([np.cos(2 * np.radians(psi[m])), np.sin(2 * np.radians(psi[m])), mjd[m]]))
    print(f'  corr(cos2psi, t) = {rr[0, 2]:+.2f}, corr(sin2psi, t) = {rr[1, 2]:+.2f}')
    # 2. shape prediction
    re_, n_, q_, pa_, typ = tractor_shape(k)
    for al in (0.35, 0.71):
        amp_p, psimax_p = predicted_modulation(re_, n_, q_, pa_, al=al)
        print(f'  predicted from LS DR10 {typ} (re {re_:.2f}", n {n_:.1f}, b/a {q_:.2f}, PA {pa_:.0f}): '
              f'AL width {al}" -> 2psi amp {100 * amp_p:.1f}%, psi_max {psimax_p:.0f} deg')
    # 3. pre vs post flare residuals
    w0 = mjd[~q].min() if (~q).any() else np.inf; w1 = mjd[~q].max() if (~q).any() else -np.inf
    for lab, sel in (('pre-flare', m & (mjd < w0)), ('post-flare', m & (mjd > w1))):
        if sel.sum():
            r = d0[sel]
            print(f'  {lab:10s} quiescent residual mean {np.mean(r):+5.2f} +/- {np.std(r, ddof=1) / np.sqrt(sel.sum()) if sel.sum() > 1 else np.nan:.2f} e/s (N={sel.sum()})')
        else:
            print(f'  {lab:10s} no quiescent transits')
    # 4. flare-flux sensitivity to the host model
    fl = ~q
    print('  flare-window G flux (e/s) under each host model:   MJD: ' + ' '.join(f'{x:7.0f}' for x in mjd[fl]))
    base = None
    for mod in MODELS:
        cc = res[mod][0]; h = X_of(mod, psi, mjd) @ cc; dd = (f - h)[fl]
        if mod == '2psi': base = dd
        print(f'    {mod:11s} ' + ' '.join(f'{x:7.1f}' for x in dd))
    allm = np.array([f[fl] - X_of(mod, psi, mjd)[fl] @ res[mod][0] for mod in MODELS])
    spread = allm.max(0) - allm.min(0)
    print(f'  max spread between host models: {spread.max():.1f} e/s; median {np.median(spread):.1f} e/s; '
          f'median error of a flare point {np.median(de0[fl]):.1f} e/s; peak flare flux {np.nanmax(base):.1f} e/s')
    report[k] = dict(spread_max=float(spread.max()), spread_med=float(np.median(spread)))

# 5. Gaia G vs image differences at near-simultaneous epochs
print('\n===== Gaia G (host-subtracted, AB uJy) vs CFHT/DECam differences')
I = Table.read('out/image_diff_phot.ecsv'); I = I[I['adopted'] & (I['kind'] == 'flare')]
for k in TARGETS:
    g = T[(T['target'] == k) & (T['band'] == 'G')]; g = g[np.argsort(g['mjd'])]
    for b in np.unique(I['band'][I['target'] == k]):
        s = I[(I['target'] == k) & (I['band'] == b)]
        for mj in np.unique(np.round(s['mjd'], 2)):
            q = s[np.abs(s['mjd'] - mj) < 0.05]
            fi = np.average(q['diff_ujy'], weights=1 / q['err_tot_ujy'] ** 2); ei = q['err_tot_ujy'].min()
            near = g[np.abs(g['mjd'] - mj) < 40]
            if len(near) == 0: continue
            j = np.argmin(np.abs(near['mjd'] - mj))
            # linear interpolation between bracketing G transits if both within 40 d
            before = near[near['mjd'] <= mj]; after = near[near['mjd'] >= mj]
            if len(before) and len(after):
                b0, a0 = before[-1], after[0]
                gi = b0['diff_ujy'] if a0['mjd'] == b0['mjd'] else b0['diff_ujy'] + (a0['diff_ujy'] - b0['diff_ujy']) * (mj - b0['mjd']) / (a0['mjd'] - b0['mjd'])
                how = f'interp {b0["mjd"]:.0f}-{a0["mjd"]:.0f}'
            else:
                gi = near['diff_ujy'][j]; how = f'nearest {near["mjd"][j]:.0f} ({near["mjd"][j] - mj:+.0f} d)'
            print(f'  {k} {q["mosfit_band"][0]:12s} MJD {mj:8.1f}: image {fi:5.1f} +/- {ei:.1f}   Gaia G {gi:5.1f} ({how})   ratio {fi / gi:.2f}')
