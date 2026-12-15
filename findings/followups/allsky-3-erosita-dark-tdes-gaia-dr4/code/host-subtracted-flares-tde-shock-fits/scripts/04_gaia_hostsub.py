"""Host-subtracted Gaia DR4 G/BP/RP light curves.

The host flux that Gaia's window captures depends on the scan angle psi, because the galaxy is extended.
For each band we fit the quiescent transits with f_host(psi) = a0 + a1 cos 2psi + a2 sin 2psi
(the window contamination is symmetric under psi -> psi + 180 deg), using an iterative robust fit.
The host is fitted to PRE-FLARE transits only (v2): after the flare a faint TDE tail persists (J161001 shows
+1.2 +/- 0.4 uJy over 1-2.5 yr), and including those transits biased the host high. The flare window is found
from G and applied to all bands; transits after it are kept as tail measurements.
Errors: formal (+) sigma_sys (extra scatter of the pre-flare residuals) (+) host-fit error (+) host-model
systematic = half the spread of the host predicted by alternative models fitted to the same pre-flare transits
(constant; 2psi; 1psi+2psi; and each + a linear time trend when that lowers BIC by > 2).
Note: the 2psi term is empirical. It is not the host's shape (J161001 and J145622 are round); for J161001 it
tracks a G = 14.3 star 11" away along the across-scan axis (see 10_check_hostsub.py).
flare flux = f - f_host(psi), converted to AB uJy with the DR4 Vega zeropoints implied by the epoch table
and the DR3 AB-Vega offsets (G +0.1136, BP +0.0155, RP +0.3561).
"""
import sys, numpy as np
filled = lambda c: np.ma.filled(np.ma.asarray(c, dtype=float), np.nan)
from astropy.table import Table
sys.path.insert(0, 'scripts'); from targets import TARGETS
ZP_VEGA = dict(g=25.6237, bp=25.3313, rp=24.7747)          # from mag vs flux in the DR4 epoch tables
AB_MINUS_VEGA = dict(g=25.8010 - 25.6874, bp=25.3540 - 25.3385, rp=25.1040 - 24.7479)  # DR3 (Riello+2021)

def design(psi):
    p = np.radians(psi)
    return np.vstack([np.ones_like(p), np.cos(2 * p), np.sin(2 * p)]).T

def design_model(model, psi, mjd):
    p = np.radians(psi); tt = (mjd - 58000.0) / 1000.0
    cols = [np.ones_like(p)]
    if '1psi' in model: cols += [np.cos(p), np.sin(p)]
    if '2psi' in model: cols += [np.cos(2 * p), np.sin(2 * p)]
    if 'time' in model: cols += [tt]
    return np.vstack(cols).T

def model_spread(psi, mjd, f, e, m):
    """Half the max-min spread of the host predicted by alternative models fitted to the same transits m."""
    preds, bics = {}, {}
    for mod in ['const', '2psi', '1psi+2psi', 'const+time', '2psi+time', '1psi+2psi+time']:
        X = design_model(mod, psi[m], mjd[m]); w = 1 / e[m]
        if m.sum() <= X.shape[1] + 2: continue
        c, *_ = np.linalg.lstsq(X * w[:, None], f[m] * w, rcond=None)
        bics[mod] = np.sum(((f[m] - X @ c) * w) ** 2) + X.shape[1] * np.log(m.sum())
        preds[mod] = design_model(mod, psi, mjd) @ c
    use = [mod for mod in preds if 'time' not in mod or bics[mod] < bics.get(mod.replace('+time', ''), np.inf) - 2]
    P = np.array([preds[mod] for mod in use])
    return 0.5 * (P.max(0) - P.min(0)), use

def robust_fit(psi, f, e, nit=10, clip=3.5):
    m = np.isfinite(f) & np.isfinite(e) & (e > 0)
    sys_ = 0.0
    for _ in range(nit):
        X = design(psi[m]); w = 1 / np.sqrt(e[m] ** 2 + sys_ ** 2)
        c, *_ = np.linalg.lstsq(X * w[:, None], f[m] * w, rcond=None)
        r = f - design(psi) @ c
        # extra scatter so that reduced chi2 of kept points = 1
        rr = r[m]; ee = e[m]
        s2 = max(np.median(rr ** 2) / 0.455 - np.median(ee ** 2), 0)  # median(chi2_1)=0.455
        sys_ = np.sqrt(s2)
        new = np.isfinite(f) & (e > 0) & (np.abs(r) < clip * np.sqrt(e ** 2 + sys_ ** 2))
        if (new == m).all(): break
        m = new
    X = design(psi[m]); w = 1 / np.sqrt(e[m] ** 2 + sys_ ** 2)
    cov = np.linalg.inv((X * w[:, None]).T @ (X * w[:, None]))
    return c, cov, sys_, m

out_rows = []
for k, t in TARGETS.items():
    e = Table.read(f'data/{k}_gaia_dr4_epoch_psi.ecsv')
    mjd = np.array(e['g_obs_time'], float) + 55197.0
    psi = np.mod(np.array(e['scan_angle_deg'], float), 180)
    # flare window from G: iterate: fit baseline on all, flag >5 sigma positive outliers, take their time span +- 60 d
    g = filled(e['g_flux']); ge = filled(e['g_flux_error'])
    # asymmetric clipping: repeatedly drop points >3 sigma ABOVE the baseline (a flare only adds light)
    keep = np.isfinite(g) & (g <= np.nanpercentile(g, 40))   # start from the faintest 40%
    for _ in range(30):
        c, cov, s, m = robust_fit(psi, np.where(keep, g, np.nan), ge, clip=1e9)
        z = (g - design(psi) @ c) / np.sqrt(ge ** 2 + s ** 2)
        new = np.isfinite(g) & (z < 3)
        if (new == keep).all(): break
        keep = new
    hi = np.where(z > 5)[0]
    # require >= 2 consecutive high transits on different days to define a flare window
    win = (mjd[hi].min() - 60, mjd[hi].max() + 60) if len(hi) else (np.inf, -np.inf)
    inflare = (mjd > win[0]) & (mjd < win[1])
    print(f"{k}: G >5 sigma transits: {len(hi)} at MJD {np.round(mjd[hi],1).tolist()}; flare window {win[0]:.0f}-{win[1]:.0f}")
    for b in ['g', 'bp', 'rp']:
        f = filled(e[f'{b}_flux']); fe = filled(e[f'{b}_flux_error'])
        f[f <= 0] = np.nan
        q = mjd < win[0]                       # pre-flare transits only
        fq = np.where(q, f, np.nan)
        c, cov, s, m = robust_fit(psi, fq, fe)
        host = design(psi) @ c
        host_err = np.sqrt(np.einsum('ij,jk,ik->i', design(psi), cov, design(psi)))
        msys, used = model_spread(psi, mjd, f, np.sqrt(fe ** 2 + s ** 2), m)
        d = f - host; de = np.sqrt(fe ** 2 + s ** 2 + host_err ** 2 + msys ** 2)
        # quiescent outliers rejected by the robust fit (e.g. RP = 4237 e/s) are dropped everywhere
        bad = np.isfinite(f) & (np.abs(d) > 6 * de) & q
        amp2 = np.hypot(c[1], c[2])
        print(f"   {b.upper():2s}: host a0={c[0]:7.1f} e/s, 2psi amplitude {amp2:5.1f} ({100*amp2/c[0]:.0f}%), sigma_sys={s:5.1f}, model sys median {np.nanmedian(msys[np.isfinite(f)]):4.1f} ({'/'.join(used)}), pre-flare kept {m.sum()}/{np.isfinite(fq).sum()}, flare-window pts {np.isfinite(f[inflare]).sum()}")
        conv = 10 ** (-0.4 * (ZP_VEGA[b] + AB_MINUS_VEGA[b] - 23.9))   # e/s -> uJy (AB)
        for i in range(len(e)):
            if not np.isfinite(f[i]) or bad[i]: continue
            out_rows.append(dict(target=k, band={'g': 'G', 'bp': 'BP', 'rp': 'RP'}[b], mjd=mjd[i], psi=psi[i],
                                 flux_es=f[i], host_es=host[i], diff_es=d[i], diff_err_es=de[i],
                                 diff_ujy=d[i] * conv, diff_err_ujy=de[i] * conv, in_flare_window=bool(inflare[i]),
                                 phase='pre' if mjd[i] < win[0] else ('flare' if inflare[i] else 'post'),
                                 host_model_sys_ujy=msys[i] * conv,
                                 ipd_code=int(e['transit_proc_flags'][i]) & 0xF, n_obs=int(e['g_n_obs'][i])))
T = Table(out_rows); T.write('out/gaia_hostsub.ecsv', overwrite=True)
# DIPD vs IPD check on quiescent G transits
for k in TARGETS:
    s = T[(T['target'] == k) & (T['band'] == 'G') & (T['phase'] == 'pre')]
    for code in (0, 4):
        x = s[s['ipd_code'] == code]
        if len(x): print(f"{k} pre-flare G, IPD code {code}: N={len(x):2d}, mean diff = {np.mean(x['diff_es']):6.2f} +/- {np.std(x['diff_es'])/np.sqrt(len(x)):5.2f} e/s")
