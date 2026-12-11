"""Search the DASCH (Harvard) plates for historical eclipses of TYC 8036-594-1.

Fetches the DASCH DR7 light curves of the target and ten comparison stars
with daschlab, cleans them, predicts eclipse times from the TESS + ASAS-SN
ephemeris, and fits the eclipse depth as a free scale factor A on a grid of
trial periods (A = 1 is the eclipse seen by TESS/ASAS-SN, A = 0 is no eclipse).
The same test is run on every comparison star as a control.

Run:
    uv run --no-project --with daschlab,matplotlib python dasch_eclipse_search.py

Writes dasch_target.csv, dasch_comparisons.csv, period_scan.csv,
in_eclipse_plates.csv and results.json next to this script. DASCH data are
cached in a temporary folder (not committed).
"""

import contextlib
import io
import json
import os
import sys
import tempfile
import warnings

import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.table import Table
from astropy.time import Time
import astropy.units as u

warnings.filterwarnings("ignore")
try:  # keep the machine responsive
    import psutil

    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS if os.name == "nt" else 10)
except Exception:
    pass

import daschlab  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(tempfile.gettempdir(), "dasch-tic-369602295")

RA, DEC = 21.744625, -47.565608  # parent finding, Gaia epoch 2016.0
TARGET = SkyCoord(RA, DEC, unit="deg")

# Ephemeris inputs from the parent finding (findings/code/tic-369602295-eclipses/results.json).
# BTJD = BJD_TDB - 2457000. 1-sigma ranges of the ASAS-SN times as published there.
EPOCHS = [
    (-1, 1040.675, (1040.630, 1040.685)),  # ASAS-SN 2017-10-14
    (0, 2091.002864686881, None),  # TESS S29
    (1, 3141.440, (3141.410, 3141.440)),  # ASAS-SN 2023-07-15
]
SIG_TESS = 0.005  # d, adopted for the TESS mid-time (V-shaped, 2-min cadence fit)
# TESS eclipse profile: fractional flux drop vs |t - tc| in days (parent results.json)
PROF_DT = np.array([0.0, 0.5, 0.75, 1.0, 1.25])
PROF_DEPTH = np.array([0.14664, 0.09838, 0.05381, 0.01379, 0.0])

COMP_IDS = ["APASS_J012636.1-472721", "APASS_J012648.7-472626", "APASS_J012621.8-474104",
            "APASS_J012718.2-472249", "APASS_J012738.0-474330", "APASS_J012554.1-473809",
            "APASS_J012632.4-471950", "APASS_J012637.8-473140", "APASS_J012647.7-472735",
            "APASS_J012736.8-473143"]
CLIP = 0.5  # mag; residuals beyond this (> ~5 sigma) are dropped as plate defects
P_GRID = np.round(np.arange(1049.40, 1051.4001, 0.001), 4)
EXCL_Z = 3.0


def template_mag(dt):
    """Eclipse depth in magnitudes at |dt| days from mid-eclipse (TESS shape, grey)."""
    f = np.interp(np.abs(dt), PROF_DT, PROF_DEPTH, right=0.0)
    return -2.5 * np.log10(1.0 - f)


def ephemeris():
    E = np.array([e[0] for e in EPOCHS], float)
    T = np.array([e[1] for e in EPOCHS])
    sig = np.array([SIG_TESS if r is None else (r[1] - r[0]) / 2 for _, _, r in EPOCHS])
    W = np.diag(1 / sig**2)
    X = np.vstack([np.ones_like(E), E]).T
    cov = np.linalg.inv(X.T @ W @ X)
    T0, P = cov @ X.T @ W @ T
    resid = T - (T0 + P * E)
    chi2 = float(np.sum((resid / sig) ** 2))
    scale = max(1.0, np.sqrt(chi2 / (len(T) - 2)))
    cov_s = cov * scale**2
    return dict(T0=float(T0), P=float(P), sig_T0=float(np.sqrt(cov_s[0, 0])),
                sig_P=float(np.sqrt(cov_s[1, 1])), cov_T0P=float(cov_s[0, 1]),
                chi2=chi2, err_scale=float(scale), epoch_sig=sig.tolist(),
                resid=resid.tolist())


def quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return fn(*a, **k)


def load_star(sess, idx, exps):
    lc = quiet(sess.lightcurve, idx)
    n_all = len(lc)
    quiet(lc.apply_standard_rejections)  # HIGH_BACKGROUND, LARGE_ISO_RMS, LARGE_LOCAL_SMOOTH_RMS, CLOSE_TO_LIMITING, BIN_DRAD_UNKNOWN
    g = quiet(lambda: lc.drop.rejected(verbose=False).keep_only.detected(verbose=False))

    def col(name):
        c = g[name]
        c = getattr(c, "value", c)
        if hasattr(c, "filled"):
            c = c.filled(np.nan)
        return np.asarray(c, float)

    mag = col("magcal_magdep")
    t = Time(g["time"].jd, format="jd", scale="utc",
             location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m))
    bjd = (t.tdb + t.light_travel_time(TARGET, kind="barycentric")).jd
    tab = Table()
    tab["series"] = np.asarray(g["series"]).astype(str)
    tab["platenum"] = np.asarray(g["platenum"], int)
    tab["expnum"] = np.asarray(g["expnum"], int)
    tab["year"] = np.round(t.jyear, 4)
    tab["btjd"] = np.round(bjd - 2457000.0, 4)
    tab["mag"] = np.round(mag, 3)
    tab["mag_rms"] = np.round(col("magcal_magdep_rms"), 3)
    tab["lim_mag"] = np.round(col("limiting_mag_local"), 2)
    eid = np.asarray(g["exp_local_id"], int)
    tab["exptime_min"] = np.round(np.array([exps[i] if i in exps else np.nan for i in eid], float), 1)
    tab = tab[np.isfinite(tab["mag"])]
    # residual about the median of the same plate series (series zero points differ)
    res = np.full(len(tab), np.nan)
    gmed = np.median(tab["mag"])
    for s in np.unique(tab["series"]):
        m = tab["series"] == s
        res[m] = tab["mag"][m] - (np.median(tab["mag"][m]) if m.sum() >= 5 else gmed)
    tab["resid"] = np.round(res, 3)
    return tab, n_all


def plate_key(tab):
    return np.char.add(np.char.add(tab["series"].astype(str), "_"),
                       np.char.add(tab["platenum"].astype(str),
                                   np.char.add("_", tab["expnum"].astype(str))))


def add_sigma(tab, rcol):
    """Per-series robust scatter (1.4826 MAD), floored at the whole-star value for small series."""
    r = np.asarray(tab[rcol], float)
    gs = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
    sig = np.full(len(tab), gs)
    for s in np.unique(tab["series"]):
        m = tab["series"] == s
        if m.sum() >= 20:
            sig[m] = 1.4826 * np.nanmedian(np.abs(r[m] - np.nanmedian(r[m])))
    return sig


def scan(btjd, d, sig, T0, periods):
    """Least-squares depth scale A(P) for model d = A * template(dt)."""
    out = np.zeros((len(periods), 4))
    w = 1.0 / sig**2
    for k, P in enumerate(periods):
        E = np.round((btjd - T0) / P)
        dt = btjd - (T0 + P * E)
        D = template_mag(dt)
        sdd = np.sum(w * D * D)
        if sdd <= 0:
            out[k] = (np.nan, np.inf, 0, 0)
            continue
        A = np.sum(w * D * d) / sdd
        out[k] = (A, 1 / np.sqrt(sdd), np.sum(np.abs(dt) < 1.0), np.sum(np.abs(dt) < 0.5))
    return out


def main():
    os.makedirs(CACHE, exist_ok=True)
    sess = quiet(daschlab.open_session, CACHE)
    quiet(sess.select_target, coords=TARGET)
    quiet(sess.select_refcat, "apass")
    rc = quiet(sess.refcat)
    sep = rc["pos"].separation(TARGET).arcsec
    assert sep[0] < 2.0, f"nearest APASS star is {sep[0]:.1f} arcsec away"
    names = np.asarray(rc["ref_text"]).astype(str)
    quiet(sess.exposures)  # downloads and caches exposures.ecsv
    ex = Table.read(os.path.join(CACHE, "exposures.ecsv"))
    exps = {int(i): float(v) for i, v in zip(ex["local_id"], np.asarray(getattr(ex["exptime"], "value", ex["exptime"]), float))}

    eph = ephemeris()
    T0, P0 = eph["T0"], eph["P"]

    tgt, n_tgt_all = load_star(sess, 0, exps)
    comps = {}
    info = {}
    for cid in COMP_IDS:
        idx = int(np.where(names == cid)[0][0])
        tab, n_all = load_star(sess, idx, exps)
        comps[cid] = tab
        info[cid] = dict(apass_mag=float(rc["stdmag"][idx]), color=float(rc["color"][idx]),
                         sep_arcmin=round(float(sep[idx]) / 60, 2), n_rows=n_all)

    # Per-plate zero-point correction: median residual of the comparison stars on the same plate,
    # excluding the star being corrected (leave-one-out for the comparisons).
    keys = {cid: plate_key(t) for cid, t in comps.items()}
    tkey = plate_key(tgt)

    def corr_for(key_arr, exclude=None):
        c = np.full(len(key_arr), np.nan)
        n = np.zeros(len(key_arr), int)
        lookup = {}
        for cid, t in comps.items():
            if cid == exclude:
                continue
            for k, r in zip(keys[cid], np.asarray(t["resid"], float)):
                lookup.setdefault(k, []).append(r)
        for i, k in enumerate(key_arr):
            v = lookup.get(k, [])
            n[i] = len(v)
            if len(v) >= 3:
                c[i] = np.median(v)
        return c, n

    c, n = corr_for(tkey)
    tgt["zp_corr"] = np.round(c, 3)
    tgt["n_comp"] = n
    tgt["dresid"] = np.round(tgt["resid"] - np.nan_to_num(c, nan=0.0), 3)
    tgt["dresid"][~np.isfinite(c)] = np.nan
    for cid, t in comps.items():
        c, n = corr_for(keys[cid], exclude=cid)
        t["dresid"] = np.round(np.where(np.isfinite(c), t["resid"] - np.nan_to_num(c), np.nan), 3)

    # Choose the residual that has the lower scatter for the target (reported both ways).
    def mad(x):
        x = np.asarray(x, float)
        x = x[np.isfinite(x)]
        return 1.4826 * np.median(np.abs(x - np.median(x))), len(x)

    s_raw, n_raw = mad(tgt["resid"])
    s_dif, n_dif = mad(tgt["dresid"])

    results = dict(
        target=dict(ra=RA, dec=DEC, apass_B=float(rc["stdmag"][0]), apass_BV=float(rc["color"][0]),
                    n_rows=n_tgt_all, n_good=len(tgt),
                    year_range=[float(np.min(tgt["year"])), float(np.max(tgt["year"]))],
                    scatter_series_resid=s_raw, n_series_resid=n_raw,
                    scatter_diff_resid=s_dif, n_diff_resid=n_dif),
        ephemeris=eph,
        template=dict(dt_d=PROF_DT.tolist(), depth_flux=PROF_DEPTH.tolist(),
                      depth_mag_center=float(template_mag(0.0)),
                      note="TESS profile assumed grey; ASAS-SN g/V depths 0.176/0.184 mag in 2017"),
        comparisons=info, clip_mag=CLIP,
    )

    # Timing uncertainty of the back-projected ephemeris
    def sig_t(E):
        return float(np.sqrt(eph["sig_T0"] ** 2 + (E * eph["sig_P"]) ** 2 + 2 * E * eph["cov_T0P"]))

    yrs = np.asarray(tgt["year"])
    Emin = np.round((tgt["btjd"].min() - T0) / P0)
    Emax = np.round((tgt["btjd"].max() - T0) / P0)
    results["ephemeris"]["E_range_plates"] = [int(Emin), int(Emax)]
    results["ephemeris"]["sig_t_at_E"] = {str(int(E)): round(sig_t(E), 3) for E in [Emin, -30, -20, Emax]}

    # Feasibility: expected in-eclipse plates
    P_window = {}
    for w in (0.5, 1.0, 1.25):
        P_window[str(w)] = round(len(tgt) * 2 * w / P0, 2)
    results["expected_plates_within_dt"] = P_window

    out_tables = {}
    for label, rcol in (("series", "resid"), ("diff", "dresid")):
        m = np.isfinite(np.asarray(tgt[rcol], float)) & (np.abs(np.asarray(tgt[rcol], float)) < CLIP)
        sig = add_sigma(tgt[m], rcol)
        sc = scan(np.asarray(tgt["btjd"][m]), np.asarray(tgt[rcol][m], float), sig, T0, P_GRID)
        # comparison-star control: same scan on each comparison star
        zc = []
        for cid, t in comps.items():
            mc = np.isfinite(np.asarray(t[rcol], float)) & (np.abs(np.asarray(t[rcol], float)) < CLIP)
            sgc = add_sigma(t[mc], rcol)
            scc = scan(np.asarray(t["btjd"][mc]), np.asarray(t[rcol][mc], float), sgc, T0, P_GRID)
            zc.append(scc[:, 0] / scc[:, 1])
        zc = np.array(zc)
        in3 = np.abs(P_GRID - P0) <= 3 * eph["sig_P"]
        zc_f = zc[np.isfinite(zc)]
        ztgt = sc[:, 0] / sc[:, 1]
        s_emp = float(np.std(zc_f))
        sigA_eff = sc[:, 1]
        # Empirical null: for a comparison star the true A is 0, so -z_comp is the distribution of
        # (A_true - A_hat)/sigA. Its one-sided 99.865% point replaces the Gaussian 3.0.
        z_excl = float(np.quantile(-zc_f, 0.99865))
        z_det = float(np.quantile(zc_f, 0.99865))
        excl = (1 - sc[:, 0]) / sigA_eff > max(EXCL_Z, z_excl)
        det = sc[:, 0] / sigA_eff
        Psig = eph["sig_P"]
        good = np.isfinite(sc[:, 0])
        k0 = int(np.argmin(np.abs(P_GRID - P0)))
        kbest = int(np.nanargmax(np.where(in3 & good, det, -np.inf)))
        results[f"scan_{label}"] = dict(
            n_plates=int(m.sum()), median_sigma=float(np.median(sig)),
            comp_z_std=s_emp, comp_z_max_abs=float(np.max(np.abs(zc_f))),
            comp_frac_z_gt3=float(np.mean(zc_f > 3)),
            z_threshold_exclusion=max(EXCL_Z, z_excl), z_threshold_detection=max(EXCL_Z, z_det),
            n_P_with_plate_dt_lt_1d=int(np.sum(sc[in3, 2] > 0)), n_P_in_3sig=int(in3.sum()),
            target_z_max_all=float(np.nanmax(det)), P_at_zmax_all=float(P_GRID[int(np.nanargmax(det))]),
            at_P0=dict(P=float(P_GRID[k0]), A=float(sc[k0, 0]), sigA=float(sigA_eff[k0]),
                       n_dt1=int(sc[k0, 2]), n_dt05=int(sc[k0, 3])),
            best_in_3sig=dict(P=float(P_GRID[kbest]), A=float(sc[kbest, 0]), sigA=float(sigA_eff[kbest]),
                              z=float(det[kbest]), n_dt1=int(sc[kbest, 2])),
            P_3sig_range=[float(P0 - 3 * Psig), float(P0 + 3 * Psig)],
            frac_3sig_excluded=float(np.mean(excl[in3])),
            frac_3sig_testable=float(np.mean(np.isfinite(sigA_eff[in3]) & (sigA_eff[in3] < 1 / EXCL_Z))),
            frac_grid_excluded=float(np.mean(excl)),
        )
        out_tables[label] = (sc, sigA_eff, excl, zc)

    main_label = "diff" if s_dif < s_raw else "series"
    results["main_residual"] = main_label
    sc, sigA_eff, excl, zc = out_tables[main_label]
    ps = Table()
    ps["P_d"] = P_GRID
    ps["A"] = np.round(sc[:, 0], 4)
    ps["sigA"] = np.round(sigA_eff, 4)
    ps["n_dt_lt_1d"] = sc[:, 2].astype(int)
    ps["n_dt_lt_0p5d"] = sc[:, 3].astype(int)
    ps["excluded_3sig"] = excl.astype(int)
    ps["comp_z_min"] = np.round(np.nanmin(zc, axis=0), 3)
    ps["comp_z_max"] = np.round(np.nanmax(zc, axis=0), 3)
    ps.write(os.path.join(HERE, "period_scan.csv"), overwrite=True)

    # Excluded period intervals inside the ASAS-SN 3-sigma range
    in3 = np.abs(P_GRID - P0) <= 3 * eph["sig_P"]
    runs, start = [], None
    for k in range(len(P_GRID)):
        if excl[k] and in3[k] and start is None:
            start = k
        if (not (excl[k] and in3[k]) or k == len(P_GRID) - 1) and start is not None:
            end = k - 1 if not (excl[k] and in3[k]) else k
            runs.append([float(P_GRID[start]), float(P_GRID[end])])
            start = None
    # For each excluded interval: the plates that drive it (|dt| < 1 d at the interval centre),
    # their residuals, the expected depth, and the comparison stars' residuals on the same plates.
    rcol_m = "resid" if main_label == "series" else "dresid"
    ckey = {cid: dict(zip(keys[cid], np.asarray(t[rcol_m], float))) for cid, t in comps.items()}
    iv = []
    for a, b in runs:
        Pc = 0.5 * (a + b)
        bt = np.asarray(tgt["btjd"])
        E = np.round((bt - T0) / Pc)
        dt = bt - (T0 + Pc * E)
        drv = []
        for i in np.where(np.abs(dt) < 1.0)[0]:
            k = tkey[i]
            cr = [v[k] for v in ckey.values() if k in v and np.isfinite(v[k])]
            drv.append(dict(plate=f"{tgt['series'][i]}{tgt['platenum'][i]}", year=float(tgt["year"][i]),
                            dt_d=round(float(dt[i]), 2), resid_mag=float(tgt[rcol_m][i]),
                            expected_mag=round(float(template_mag(dt[i])), 3),
                            comp_resid_median=round(float(np.median(cr)), 3) if cr else None,
                            comp_resid_n=len(cr)))
        nights = len({int(np.floor(d["year"] * 365.25)) for d in drv})
        iv.append(dict(P_range=[a, b], plates=drv, n_nights=nights))
    results["excluded_intervals_in_3sig"] = iv
    prior = np.exp(-0.5 * ((P_GRID - P0) / eph["sig_P"]) ** 2)
    results["prior_mass_excluded"] = float(np.sum(prior * excl) / np.sum(prior))
    results["prior_mass_with_plate_dt_lt_0p5d"] = float(np.sum(prior * (sc[:, 3] > 0)) / np.sum(prior))

    # Plates within 1.25 d of a predicted eclipse for any P in the 3-sigma range
    rows = []
    rcol = "dresid" if main_label == "diff" else "resid"
    for i in range(len(tgt)):
        bt = tgt["btjd"][i]
        E = np.round((bt - T0) / P0)
        tc = T0 + P0 * E
        st = sig_t(E)
        dt0 = bt - tc
        if abs(dt0) < 1.25 + 3 * abs(E) * eph["sig_P"]:
            rows.append((tgt["series"][i], int(tgt["platenum"][i]), float(tgt["year"][i]), float(bt), int(E),
                         round(dt0, 3), round(st, 3), float(tgt[rcol][i]), float(tgt["exptime_min"][i])))
    ie = Table(rows=rows, names=["series", "platenum", "year", "btjd", "E", "dt_P0_d", "sig_tc_d", "resid_mag", "exptime_min"]) if rows else Table()
    ie.write(os.path.join(HERE, "in_eclipse_plates.csv"), overwrite=True)
    results["n_plates_near_any_allowed_eclipse"] = len(rows)

    # Stack at P0: in-eclipse (|dt|<0.75 d) vs out-of-eclipse plates
    def stack(t, col, P):
        r = np.asarray(t[col], float)
        m = np.isfinite(r) & (np.abs(r) < CLIP)
        E = np.round((np.asarray(t["btjd"]) - T0) / P)
        dt = np.asarray(t["btjd"]) - (T0 + P * E)
        ine = m & (np.abs(dt) < 0.75)
        oot = m & (np.abs(dt) > 3.0)
        s = 1.4826 * np.median(np.abs(r[oot] - np.median(r[oot])))
        exp = float(np.mean(template_mag(dt[ine]))) if ine.sum() else np.nan
        return dict(n_in=int(ine.sum()), mean_in=float(np.mean(r[ine])) if ine.sum() else None,
                    err_in=float(s / np.sqrt(ine.sum())) if ine.sum() else None,
                    expected_in=exp, n_out=int(oot.sum()), median_out=float(np.median(r[oot])), sigma_out=float(s))

    results["stack_P0_target"] = stack(tgt, rcol, P0)

    # Marginal stack: each plate's expected eclipse depth averaged over the period posterior
    # N(P0, sig_P), then one depth scale A fitted to all plates. Same for each comparison star.
    Pw = np.linspace(P0 - 4 * eph["sig_P"], P0 + 4 * eph["sig_P"], 801)
    wP = np.exp(-0.5 * ((Pw - P0) / eph["sig_P"]) ** 2)
    wP /= wP.sum()

    def marg(t, col):
        r = np.asarray(t[col], float)
        m = np.isfinite(r) & (np.abs(r) < CLIP)
        bt = np.asarray(t["btjd"])[m]
        Dm = np.zeros(m.sum())
        for P, w in zip(Pw, wP):
            E = np.round((bt - T0) / P)
            Dm += w * template_mag(bt - (T0 + P * E))
        sig = add_sigma(t[m], col)
        sdd = np.sum(Dm**2 / sig**2)
        A = np.sum(Dm * r[m] / sig**2) / sdd
        return dict(A=float(A), sigA=float(1 / np.sqrt(sdd)), sum_expected_depth_mag=float(Dm.sum()),
                    n_plates_P_in_eclipse_gt_10pct=int(np.sum(Dm > 0.1 * template_mag(0.0))))

    results["marginal_stack_target"] = marg(tgt, rcol)
    results["marginal_stack_comps"] = {cid: marg(t, rcol) for cid, t in comps.items()}
    zs = [v["A"] / v["sigA"] for v in results["marginal_stack_comps"].values()]
    results["marginal_stack_comps_z_std"] = float(np.std(zs))
    results["stack_P0_comps"] = {cid: stack(t, rcol, P0) for cid, t in comps.items()}

    tgt.write(os.path.join(HERE, "dasch_target.csv"), overwrite=True)
    rows = []
    for j, (cid, t) in enumerate(comps.items()):
        for r in t:
            rows.append((j + 1, r["series"], int(r["platenum"]), r["btjd"], r["resid"], r["dresid"]))
    # star = 1-based index into COMP_IDS (APASS names); mag = series median + resid
    Table(rows=rows, names=["star", "series", "platenum", "btjd", "resid", "dresid"]).write(
        os.path.join(HERE, "dasch_comparisons.csv"), overwrite=True)
    with open(os.path.join(HERE, "results.json"), "w") as f:
        json.dump(results, f, indent=1, default=float)
    print(json.dumps(results, indent=1, default=float))


if __name__ == "__main__":
    main()
