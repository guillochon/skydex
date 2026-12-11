"""Search the DASCH plates (1890s-1989) for eclipses of Gaia DR4 4072589080760933376.

Run from this folder:  python dasch_eclipses.py
Inputs:  dasch_photometry.csv   (made by fetch_dasch.py from DASCH DR7 through daschlab)
         ../../../../code/gaia-dr4-4072589080760933376/asassn_v3_68079318.csv  (parent finding's data)
Outputs: results.json, plate_phases.csv, scan_target.csv

Steps
1. Refit the parent ephemeris (same method as the parent's period_fit.py) and get its covariance.
2. Clean the DASCH photometry; remove a per-exposure zero point using comparison stars.
3. Fold on the ephemeris; count plates inside primary and secondary eclipse windows.
4. Scan trial periods within +-4 sigma of P. At each period, average the plates in either eclipse.
5. False-alarm checks: the same scan for every comparison star, and for the target at random phase offsets.
6. Injection test: how deep would the eclipses need to be for the scan to find them?
"""
import json, os
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.join(HERE, '..', '..', '..', '..', 'code', 'gaia-dr4-4072589080760933376')
rng = np.random.default_rng(20261210)

# ---------------------------------------------------------------- 1. ephemeris
def parent_ephemeris():
    """Same selection and three-parameter fit as the parent's period_fit.py, plus a covariance."""
    a = pd.read_csv(os.path.join(PARENT, 'asassn_v3_68079318.csv'), comment='#')
    a = a[(a.quality == 0) & (a.detected == 1)].copy()
    a['dm'] = a.mag - a.groupby(['band', 'camera']).mag.transform('median')
    a['night'] = np.floor(a.bjd - 0.5)
    n = a.groupby(['night', 'band']).agg(t=('bjd', 'mean'), dm=('dm', 'median'), n=('dm', 'size'),
                                         sd=('dm', 'std')).reset_index()
    n = n[n.n >= 2]
    ev = n[(n.dm > 0.2) & (n.sd < 0.12)].copy()
    P0, T00, S0 = 99.343, 2458247.80, 16.3
    x = ((ev.t - T00) / P0) % 1 * P0
    ecl = (np.abs(x - S0) < np.minimum(np.abs(x), np.abs(x - P0))).astype(int).values
    t = np.r_[ev.t.values, 2458247.85]
    ecl = np.r_[ecl, 0]
    def resid(p):
        P, T0, S = p
        ref = T0 + S * ecl
        return t - (ref + np.round((t - ref) / P) * P)
    sol = least_squares(resid, [P0, T00, S0])
    r = resid(sol.x)
    cov = np.linalg.inv(sol.jac.T @ sol.jac) * np.sum(r ** 2) / (len(r) - 3)
    return sol.x, cov, np.std(r), len(r)

(P0, T0, S0), COV, RMS, NEV = parent_ephemeris()
SIG = np.sqrt(np.diag(COV))
HALF = 0.30          # eclipse half-window (d): Gaia saw >= 0.20 mag depth over 13.8 h on 2018 May 9
DEPTH_G = np.array([0.22, 0.31, 0.48, 0.47, 0.29, 0.20])   # the six Gaia transits (parent finding)

# ---------------------------------------------------------------- 2. photometry
LIM_MIN = 15.9       # target B = 15.22; plates must reach >= 0.25 mag below the deepest expected eclipse
BAD = (64 | 512 | 2048 | 4096 | 32768 | 33554432)  # HIGH_BACKGROUND UNCERTAIN_DATE LARGE_ISO_RMS
                                                    # LARGE_LOCAL_SMOOTH_RMS BIN_DRAD_UNKNOWN SUSPECTED_DEFECT
BAD_PLATE = 128      # BAD_PLATE_QUALITY, removed only in the robustness check

ph = pd.read_csv(os.path.join(HERE, 'dasch_photometry.csv'))
TGT = 0
# DASCH times are heliocentric JD on the UTC scale. TT-UTC was 0-57 s over 1890-1989 and HJD differs
# from BJD by < 4 s, so HJD(UTC) + 30 s matches BJD(TDB) to better than 1 min, against a 14 h eclipse.
ph['bjd'] = ph.hjd_utc + 30.0 / 86400

def clean(df, drop_bad_plate=False):
    ok = (df.magcal_magdep.notna() & (df.limiting_mag_local >= LIM_MIN) &
          ((df.aflags & BAD) == 0) & (df.time_acc_d.fillna(1) <= 0.05))
    if drop_bad_plate:
        ok &= (df.aflags & BAD_PLATE) == 0
    return df[ok].copy()

def zero_point(df):
    """Per-exposure offset = median residual of the comparison stars (leave-one-out for comparisons)."""
    df = df.copy()
    df['r'] = df.magcal_magdep - df.groupby('local_id').magcal_magdep.transform('median')
    comps = df[df.local_id != TGT]
    g = comps.groupby('exposure').r
    df['ncomp'] = df.exposure.map(g.count()).fillna(0).astype(int)
    df['zp_loo'] = df.exposure.map(g.median())
    # leave-one-out for comparison stars: recompute the median without the star itself
    cm = df.local_id != TGT
    rows = df[cm]
    by_exp = {e: grp for e, grp in comps.groupby('exposure')}
    zl = np.empty(len(rows))
    for j, (e, lid) in enumerate(zip(rows.exposure.values, rows.local_id.values)):
        grp = by_exp[e]
        zl[j] = np.median(grp.r.values[grp.local_id.values != lid]) if len(grp) > 1 else np.nan
    df.loc[cm, 'zp_loo'] = zl
    df = df[df.ncomp - cm.astype(int) >= 5].copy()   # at least 5 other comparison stars on the exposure
    df['rc'] = df.r - df.zp_loo
    df['rc'] -= df.groupby('local_id').rc.transform('median')
    return df

def robust_sd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))

# ---------------------------------------------------------------- 3-4. fold and scan
def offsets(t, P, T0=T0, S=S0):
    """Time from the nearest primary and nearest secondary mid-eclipse (d)."""
    dp = (t - T0 + P / 2) % P - P / 2
    ds = (t - T0 - S + P / 2) % P - P / 2
    return dp, ds

PGRID = P0 + np.arange(-4 * SIG[0], 4 * SIG[0] + 1e-9, 0.0001)

def scan(t, r, sd, shift=0.0):
    """z-score of the mean in-eclipse offset at each trial period (positive = fainter)."""
    out = np.full((len(PGRID), 3), np.nan)
    for k, P in enumerate(PGRID):
        dp, ds = offsets(t + shift, P)
        inn = (np.abs(dp) < HALF) | (np.abs(ds) < HALF)
        n = inn.sum()
        out[k] = n, (r[inn].mean() if n else np.nan), (r[inn].mean() / (sd / np.sqrt(n)) if n else np.nan)
    return out

def run(drop_bad_plate=False):
    df = zero_point(clean(ph, drop_bad_plate))
    # Drop plates more than 5 robust sigma from a star's median (> 0.55 mag for the target). Both
    # eclipses are shallower than that even without blending, so this removes only plate defects.
    df['sd'] = df.groupby('local_id').rc.transform(robust_sd)
    n_out = int(((df.local_id == TGT) & (np.abs(df.rc) > 5 * df.sd)).sum())
    df = df[np.abs(df.rc) <= 5 * df.sd].copy()
    tg = df[df.local_id == TGT].sort_values('bjd')
    t, r = tg.bjd.values, tg.rc.values
    sd = robust_sd(r)
    res = dict(n_plates=len(tg), sd_mag=sd, n_outliers_removed=n_out)
    sc = scan(t, r, sd)
    res['n_in_eclipse_per_trial'] = dict(median=float(np.median(sc[:, 0])), min=int(sc[:, 0].min()),
                                         max=int(sc[:, 0].max()))
    k0 = np.argmin(np.abs(PGRID - P0))
    res['nominal'] = dict(n_in=int(sc[k0, 0]), mean_offset=None if np.isnan(sc[k0, 1]) else float(sc[k0, 1]),
                          z=None if np.isnan(sc[k0, 2]) else float(sc[k0, 2]))
    kbest = np.nanargmax(sc[:, 2])
    res['best'] = dict(P=float(PGRID[kbest]), n_in=int(sc[kbest, 0]), mean_offset=float(sc[kbest, 1]),
                       z=float(sc[kbest, 2]))
    # false alarms: comparison stars
    zc = []
    for lid, g in df[df.local_id != TGT].groupby('local_id'):
        if len(g) < 50:
            continue
        s = scan(g.bjd.values, g.rc.values, robust_sd(g.rc.values))
        zc.append(np.nanmax(s[:, 2]))
    zc = np.array(zc)
    res['comparisons'] = dict(n=len(zc), max_z_median=float(np.median(zc)),
                              frac_ge_target=float(np.mean(zc >= res['best']['z'])),
                              sd_median=float(np.median([robust_sd(g.rc) for _, g in
                                                         df[df.local_id != TGT].groupby('local_id')])))
    # false alarms: target at random phase
    zr = np.array([np.nanmax(scan(t, r, sd, shift=rng.uniform(0, P0))[:, 2]) for _ in range(300)])
    res['random_phase'] = dict(n=len(zr), max_z_median=float(np.median(zr)),
                               max_z_99=float(np.percentile(zr, 99)),
                               frac_ge_target=float(np.mean(zr >= res['best']['z'])))
    return df, tg, sc, res, zr

df, tg, sc, res, zr = run()
_, _, _, res_bp, _ = run(drop_bad_plate=True)

# ---------------------------------------------------------------- 5b. expected counts and depth
n_all_target = int((ph.local_id == TGT).sum())
stars = pd.read_csv(os.path.join(HERE, 'dasch_stars.csv'))
st0 = stars[stars.local_id == TGT].iloc[0]
res['target_dasch'] = dict(apass_b=float(st0.apass_b), apass_bv=float(st0.apass_bv),
                           n_dasch_rows=int(st0.n_dasch_rows), median_limit_all_rows=float(st0.median_limit_all_rows),
                           n_rows_limit_ge_15p9=int(((ph.local_id == TGT) & (ph.limiting_mag_local >= LIM_MIN)).sum()),
                           n_detected_limit_ge_15p9=int(((ph.local_id == TGT) & (ph.limiting_mag_local >= LIM_MIN)
                                                         & ph.magcal_magdep.notna()).sum()))
res['expected_in_eclipse'] = res['n_plates'] * 4 * HALF / P0
# Gaia neighbours within 30" dilute the eclipse in DASCH's large images. G-band flux ratio:
gaia_nb = [15.324185, 15.721955, 16.330963, 16.374382, 16.676056, 16.676836, 16.906822]   # G mag, Gaia DR3,
G_T = 13.563539                                                                           # G < 17, r < 30"
blend = float(np.sum(10 ** (-0.4 * (np.array(gaia_nb) - G_T))))
def diluted(dmag, b):
    f = 1 - 10 ** (-0.4 * dmag)
    return -2.5 * np.log10(1 - f / (1 + b))
res['depth'] = dict(gaia_peak=0.48, gaia_mean_in_window=float(DEPTH_G.mean()), blend_flux_ratio=blend,
                    peak_diluted=float(diluted(0.48, blend)),
                    mean_in_window_diluted=float(diluted(DEPTH_G.mean(), blend)))

# ---------------------------------------------------------------- 6. injection test
thr = res['random_phase']['max_z_99']
t, r, sd = tg.bjd.values, tg.rc.values, res['sd_mag']
# Inject into the target's residuals shuffled between plates, so that chance faint plates in the
# real data do not leak into the test. Recovered = scan maximum above the 99% random-phase threshold
# and within 1 sigma of the injected period.
inj_rows = []
nzero = 0
for D in [0.2, 0.3, 0.5, 0.75, 1.0, 1.5]:
    hit = 0; ntr = 200
    for _ in range(ntr):
        r = rng.permutation(tg.rc.values)
        Ptrue = P0 + rng.normal(0, SIG[0])
        Ttrue = T0 + rng.normal(0, SIG[1])
        dp_, ds_ = offsets(t, Ptrue, Ttrue)
        inn_ = (np.abs(dp_) < HALF) | (np.abs(ds_) < HALF)
        nzero += inn_.sum() == 0
        rr = r + D * inn_
        s = scan(t, rr, sd)
        k = np.nanargmax(s[:, 2])
        if s[k, 2] > thr and abs(PGRID[k] - Ptrue) < SIG[0]:
            hit += 1
    inj_rows.append(dict(depth=D, recovered=hit / ntr))
res['injection'] = dict(threshold_z=thr, trials_per_depth=200, rows=inj_rows,
                        frac_trials_no_plate_in_eclipse=nzero / (6 * 200))
# distinct nights among the in-eclipse plates at the best trial period
dpb, dsb = offsets(tg.bjd.values, res['best']['P'])
inb = (np.abs(dpb) < HALF) | (np.abs(dsb) < HALF)
res['best']['exposures'] = list(tg.exposure.values[inb])
res['best']['n_nights'] = int(len(np.unique(np.floor(tg.bjd.values[inb] - 0.5))))
res['best']['sigma_from_parent_P'] = float((res['best']['P'] - P0) / SIG[0])

# ---------------------------------------------------------------- outputs
yrs = 2000.0 + (tg.bjd.values - 2451545.0) / 365.25
res.update(dict(
    ephemeris=dict(P=P0, sigma_P=SIG[0], T0=T0, sigma_T0=SIG[1], S=S0, sigma_S=SIG[2], rms_h=RMS * 24,
                   n_events=NEV),
    window_half_d=HALF, lim_min=LIM_MIN,
    target_rows_with_limit_ge_15p5=n_all_target,
    year_range=[float(yrs.min()), float(yrs.max())],
    cycles_back=[float((T0 - tg.bjd.max()) / P0), float((T0 - tg.bjd.min()) / P0)],
    ephemeris_sigma_at_plates_d=[float(np.hypot(SIG[1], SIG[0] * (T0 - tg.bjd.max()) / P0)),
                                 float(np.hypot(SIG[1], SIG[0] * (T0 - tg.bjd.min()) / P0))],
    robustness_drop_bad_plate=dict(n_plates=res_bp['n_plates'], best=res_bp['best'],
                                   random_phase=res_bp['random_phase'], comparisons=res_bp['comparisons']),
    series_counts=tg.series.value_counts().to_dict(),
))
# deep non-detections of the target
nd = ph[(ph.local_id == TGT) & ph.magcal_magdep.isna() & (ph.limiting_mag_local >= LIM_MIN)].copy()
dp, ds = offsets(nd.bjd.values, P0)
res['deep_nondetections'] = [dict(exposure=e, bjd=float(b), lim=float(l), d_primary=float(a), d_secondary=float(c),
                                  ephem_sigma=float(np.hypot(SIG[1], SIG[0] * (T0 - b) / P0)))
                             for e, b, l, a, c in zip(nd.exposure, nd.bjd, nd.limiting_mag_local, dp, ds)]
dp, ds = offsets(tg.bjd.values, P0)
out = tg[['exposure', 'series', 'bjd', 'magcal_magdep', 'limiting_mag_local', 'ncomp', 'rc']].copy()
out['d_primary'] = dp; out['d_secondary'] = ds
out['ephem_sigma_d'] = np.hypot(SIG[1], SIG[0] * (T0 - out.bjd) / P0)
out.round(5).to_csv(os.path.join(HERE, 'plate_phases.csv'), index=False)
pd.DataFrame(dict(P=PGRID, n_in=sc[:, 0], mean_offset=sc[:, 1], z=sc[:, 2])).round(5).to_csv(
    os.path.join(HERE, 'scan_target.csv'), index=False)
np.savetxt(os.path.join(HERE, 'random_phase_maxz.txt'), zr, fmt='%.3f')

def tojson(o):
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return float(o)
    raise TypeError(type(o))
json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=tojson)
print(json.dumps(res, indent=1, default=tojson))
