"""DASCH century light curve of Gaia DR4 4404112795931977984 (IRAS F15452-0120) with an ensemble
zero-point correction from comparison stars.

Inputs: dasch_lc/stars.csv and dasch_lc/lc_<row>.ecsv written by dasch_fetch.py (daschlab 1.1, APASS refcat).

Quality cuts on each detection (DASCH magcal_magdep calibration):
  - finite magcal_magdep and magcal_magdep_rms, reject == 0
  - none of the AFLAGS listed at BAD_A below (daschlab's standard rejections plus date, defect,
    multiple-exposure and blend flags)
  - magcal_magdep_rms <= 0.5 mag where it is given
  - plate series with plate scale <= 700"/mm (see MAX_SCALE)
  - deep plates only: local limiting magnitude >= the star's APASS B + 0.5 mag (see DEPTH_MARGIN), so
    that a star near the plate limit is not measured only when noise makes it look bright
Checks: DASCH_CUT=loose|strict and DASCH_RAW=1 (see below) write *_loose, *_strict and *_raw outputs.
Ensemble correction: on each plate exposure (series, platenum, mosnum, solnum), the median of the
comparison stars' deviations from their own long-term medians is subtracted from every star. Only
exposures with >= 3 comparison detections are used. Each comparison star is corrected with the
others only (leave-one-out), so it is a fair control for the target.
Non-detections: plates whose local limit is at least 0.5 mag fainter than the target's APASS B and on
which >= 3 comparison stars are detected, but the target is not, count as candidate faint epochs.

Writes dasch_lightcurve.csv (corrected target and comparison points), dasch_summary.json.
Also: single-plate dips (occultation search), a linear trend fit (1 sigma from 2000 bootstrap
resamples) for the target and every comparison star, and an injection test of box-shaped fades.

Run: uv run --no-project -q --with numpy,astropy,daschlab python dasch_analysis.py
     (checks: prefix with DASCH_CUT=loose, DASCH_CUT=strict or DASCH_RAW=1)
"""
import json
from pathlib import Path

import numpy as np
from astropy.table import Table

HERE = Path(__file__).resolve().parent
LC = HERE / "dasch_lc"
import os
# Adopted cut: the AFLAGS that daschlab's apply_standard_rejections drops, plus UNCERTAIN_DATE,
# MULT_EXP_UNMATCHED, MULT_EXP_BLEND, SUSPECTED_DEFECT, TOO_BRIGHT, and every blend flag (CASE_B/C/BC,
# SXT_BLEND, REJECTED_BLEND). The blend flags matter because the target has an APASS B = 15.8 star 37"
# away, and SExtractor's deblending of a close pair can make either star look faint.
# DASCH_CUT=loose keeps the blend-flagged points (to show that artefact); DASCH_CUT=strict also drops
# BAD_PLATE_QUALITY.
STD = 64 | 2048 | 4096 | 8192 | 32768 | 512 | 256 | 1024 | 33554432 | 536870912
BLEND = 1048576 | 2097152 | 4194304 | 67108864 | 134217728
CUT = os.environ.get("DASCH_CUT", "adopted")
BAD_A = {"loose": STD, "adopted": STD | BLEND, "strict": STD | BLEND | 128}[CUT]
MAX_RMS = 0.5
# DASCH_RAW=1: a check that skips the ensemble zero-point (uses DASCH magcal_magdep as calibrated),
# on the same plates (still >= 3 comparison detections).
RAW = bool(os.environ.get("DASCH_RAW"))
SUFFIX = (("" if CUT == "adopted" else "_" + CUT) + ("_raw" if RAW else "")
          + ("_depth" + os.environ["DASCH_DEPTH"] if os.environ.get("DASCH_DEPTH") else ""))
# Plate series: the target is APASS B = 15.1, near the limit of most Harvard plates (median local limit
# 12.7 over all 3,228 plates). Most of its detections are on the deepest patrol plates (rb, rh, dsb,
# dsy, dnb, am, ac, ax; 391-696"/mm, 4-7"/pixel as scanned), where the 37" neighbour is still separate.
# The meteor cameras (> 700"/mm) are dropped. DEPTH_MARGIN keeps only plates whose local limit is at
# least 0.5 mag below the star's APASS B, for the target and every comparison star alike.
from daschlab.series import SERIES
MAX_SCALE = 700.0
DEPTH_MARGIN = float(os.environ.get("DASCH_DEPTH", 0.5))


def col(t, name, dtype=float):
    c = t[name]
    return np.asarray(c.filled(np.nan) if hasattr(c, "filled") else c, dtype)


def load(row, bref):
    t = Table.read(LC / f"lc_{row}.ecsv")
    m = col(t, "magcal_magdep")
    rms = col(t, "magcal_magdep_rms")
    lim = col(t, "limiting_mag_local")
    af = np.asarray(t["aflags"]).astype(np.int64)
    rej = np.asarray(t["reject"]).astype(np.int64)
    yr = np.asarray(t["time"].jyear, float)
    key = np.array([f"{s}{p}_{mo}_{so}" for s, p, mo, so in zip(t["series"], t["platenum"], t["mosnum"], t["solnum"])])
    det = np.isfinite(m)
    series = np.asarray(t["series"]).astype(str)
    narrow = np.array([SERIES[x].plate_scale <= MAX_SCALE if x in SERIES else False for x in series])
    det &= narrow
    narrow &= np.isfinite(lim) & (lim >= bref + DEPTH_MARGIN)
    det &= narrow
    good = det & ~(rms > MAX_RMS) & ((af & BAD_A) == 0) & (rej == 0)
    return dict(m=m, rms=rms, lim=lim, yr=yr, key=key, det=det, good=good, narrow=narrow,
                series=np.asarray(t["series"]).astype(str), aflags=af)


def main():
    stars = Table.read(LC / "stars.csv")
    rows = list(stars["row"])
    roles = list(stars["role"])
    bref = {r: float(b) for r, b in zip(rows, stars["apass_B"])}
    data = {r: load(r, bref[r]) for r in rows}
    target = rows[roles.index("target")]
    comps = [r for r in rows if r != target]
    med = {r: float(np.median(data[r]["m"][data[r]["good"]])) for r in rows}
    # deviation of each good detection from the star's median, per exposure key
    dev = {r: dict(zip(data[r]["key"][data[r]["good"]], data[r]["m"][data[r]["good"]] - med[r])) for r in rows}

    def corrected(r, use):
        d = data[r]
        out = []
        for k, m, rms, yr, s, lim in zip(d["key"][d["good"]], d["m"][d["good"]], d["rms"][d["good"]],
                                         d["yr"][d["good"]], d["series"][d["good"]], d["lim"][d["good"]]):
            zs = [dev[c][k] for c in use if k in dev[c]]
            if len(zs) < 3:
                continue
            zp = 0.0 if RAW else float(np.median(zs))
            out.append((yr, m - med[r] - zp, rms, len(zs), s, k, m, lim))
        return out

    tgt = corrected(target, comps)
    comp_pts = {c: corrected(c, [x for x in comps if x != c]) for c in comps}

    def stats(pts):
        y = np.array([p[1] for p in pts])
        yr = np.array([p[0] for p in pts])
        if y.size == 0:
            return dict(n=0)
        y = y - np.median(y)
        mad = 1.4826 * np.median(np.abs(y))
        return dict(n=int(y.size), first=round(float(yr.min()), 2), last=round(float(yr.max()), 2),
                    robust_sigma=round(float(mad), 3),
                    frac_fainter_0p3=round(float(np.mean(y > 0.3)), 4),
                    frac_brighter_0p3=round(float(np.mean(y < -0.3)), 4),
                    frac_fainter_0p5=round(float(np.mean(y > 0.5)), 4))

    def deep(pts, r, margin=1.0):  # points on plates whose local limit is >= margin below the star's median
        return [p for p in pts if p[7] >= med[r] + margin]

    summ = dict(cut=CUT, raw=RAW, target_row=int(target), target_median_raw=round(med[target], 3),
                n_target_detections=int(data[target]["det"].sum()),
                n_target_good=int(data[target]["good"].sum()),
                target=stats(tgt), target_deep_plates=stats(deep(tgt, target)), comparisons={})
    for c in comps:
        s = stats(comp_pts[c])
        s["deep_plates"] = stats(deep(comp_pts[c], c))
        s.update(apass_B=float(stars["apass_B"][rows.index(c)]), apass_BV=float(stars["apass_BV"][rows.index(c)]),
                 sep_arcmin=float(stars["sep_arcmin"][rows.index(c)]), median_raw=round(med[c], 3),
                 n_good=int(data[c]["good"].sum()), n_detections=int(data[c]["det"].sum()))
        summ["comparisons"][str(c)] = s

    # yearly and 5-year binned medians of the target, with bootstrap-free error = 1.25*sigma/sqrt(n)
    y = np.array([p[1] for p in tgt])
    yr = np.array([p[0] for p in tgt])
    off = float(np.median(y))
    y = y - off
    bins = {}
    for w in (1, 5):
        edges = np.arange(1885, 1995 + w, w)
        b = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (yr >= lo) & (yr < hi)
            if s.sum() >= 5:
                v = y[s]
                sig = 1.4826 * np.median(np.abs(v - np.median(v)))
                b.append(dict(start=int(lo), end=int(hi), n=int(s.sum()), median=round(float(np.median(v)), 3),
                              err=round(float(1.2533 * max(sig, 0.05) / np.sqrt(s.sum())), 3)))
        bins[f"{w}yr"] = b
    summ["target_bins"] = bins
    for w in ("1yr", "5yr"):
        if not bins[w]:
            continue
        meds = np.array([b["median"] for b in bins[w]])
        errs = np.array([b["err"] for b in bins[w]])
        summ[f"target_{w}_max_faint"] = max(bins[w], key=lambda b: b["median"])
        summ[f"target_{w}_n_bins"] = len(meds)
        summ[f"target_{w}_n_bins_faint_3sigma"] = int(np.sum(meds > 3 * errs))
        summ[f"target_{w}_n_bins_faint_0p1"] = int(np.sum(meds > 0.1))
    # Event search: 1-yr bins whose median is > 0.1 mag faint and > 3 sigma. The same statistic on the
    # comparison stars gives the false-alarm rate per bin.
    def flagged(yr_, y_, w=1):
        y_ = y_ - np.median(y_)
        out = []
        for lo in range(1885, 1995, w):
            s = (yr_ >= lo) & (yr_ < lo + w)
            if s.sum() >= 5:
                v = y_[s]
                sig = 1.4826 * np.median(np.abs(v - np.median(v)))
                e = 1.2533 * max(sig, 0.05) / np.sqrt(s.sum())
                out.append((lo, float(np.median(v)), e, bool(np.median(v) > 0.1 and np.median(v) > 3 * e)))
        return out

    ft = flagged(yr, y)
    summ["event_search"] = dict(
        rule="1-yr bin median > 0.1 mag fainter than the long-term median and > 3 sigma (>= 5 points per bin)",
        target_bins=len(ft), target_flagged=[dict(year=a, dmag=round(b, 3), err=round(c, 3)) for a, b, c, f in ft if f],
        comparisons={})
    nb, nf = 0, 0
    for c in comps:
        fc = flagged(np.array([p[0] for p in comp_pts[c]]), np.array([p[1] for p in comp_pts[c]]))
        nb += len(fc)
        nf += sum(f for *_, f in fc)
        summ["event_search"]["comparisons"][str(c)] = dict(bins=len(fc), flagged=[a for a, b, e, f in fc if f])
    summ["event_search"]["comparison_false_alarm_per_bin"] = round(nf / max(nb, 1), 4)
    summ["event_search"]["comparison_bins_total"] = nb
    summ["event_search"]["comparison_bins_flagged"] = nf
    # the same rule on 5-yr bins
    f5 = flagged(yr, y, 5)
    nb5 = nf5 = 0
    for c in comps:
        fc = flagged(np.array([p[0] for p in comp_pts[c]]), np.array([p[1] for p in comp_pts[c]]), 5)
        nb5 += len(fc)
        nf5 += sum(f for *_, f in fc)
    summ["event_search_5yr"] = dict(target_bins=len(f5), target_flagged=[dict(year=a, dmag=round(b, 3), err=round(c, 3))
                                    for a, b, c, f in f5 if f],
                                    comparison_bins_total=nb5, comparison_bins_flagged=nf5,
                                    comparison_false_alarm_per_bin=round(nf5 / max(nb5, 1), 4))
    from math import comb
    for key in ("event_search", "event_search_5yr"):
        e = summ[key]
        pfa = e["comparison_bins_flagged"] / max(e["comparison_bins_total"], 1)
        n, k = e["target_bins"], len(e["target_flagged"])
        e["chance_of_this_many_flagged"] = round(sum(comb(n, j) * pfa**j * (1 - pfa)**(n - j) for j in range(k, n + 1)), 3)

    # Injection: box-shaped fades of depth D (0.1-0.5 mag) and length L (1, 3, 10 yr) added to the
    # target's DASCH points, starting at epochs 1886.0-1985.0 in steps of 0.25 yr. Fades of 1 and 3 yr
    # are searched with the 1-yr rule, 10-yr fades with the 5-yr rule. Recovered if a flagged bin
    # starts within [start - w, start + L]. Also reported: the fraction of start epochs with >= 10
    # points inside the fade ("well sampled") and the recovery among those.
    inj = {}
    for L, w in ((1, 1), (3, 1), (10, 5)):
        for D in (0.1, 0.2, 0.3, 0.5):
            rec = tot = rec_cov = tot_cov = 0
            for t0 in np.arange(1886.0, 1985.01, 0.25):
                inside = (yr >= t0) & (yr < t0 + L)
                yi = y + D * inside
                fl = [a_ for a_, b_, e_, f_ in flagged(yr, yi, w) if f_ and t0 - w <= a_ <= t0 + L]
                tot += 1
                rec += bool(fl)
                if inside.sum() >= 10:
                    tot_cov += 1
                    rec_cov += bool(fl)
            inj[f"L{L}yr_D{D}"] = dict(length_yr=L, depth=D, rule=f"{w}-yr bins", trials=tot, recovered=rec,
                                        fraction=round(rec / tot, 3), trials_well_sampled=tot_cov,
                                        recovered_well_sampled=rec_cov,
                                        fraction_well_sampled=round(rec_cov / max(tot_cov, 1), 3))
    summ["injection"] = inj

    # Single-plate dips (occultations shorter than the plate spacing): points fainter than the median by
    # more than 0.5 and 1.0 mag, and by more than 4x their own magcal_magdep_rms (and > 0.3 mag). The
    # same counts for each comparison star give the false-alarm rate.
    def dips(pts):
        yy = np.array([p_[1] for p_ in pts])
        yy = yy - np.median(yy)
        rr = np.array([p_[2] for p_ in pts])
        return dict(n=int(yy.size), n_gt0p5=int(np.sum(yy > 0.5)), n_gt1p0=int(np.sum(yy > 1.0)),
                    n_4sigma=int(np.sum((yy > 4 * rr) & (yy > 0.3))),
                    deepest=round(float(yy.max()), 3))
    summ["single_plate_dips"] = dict(target=dips(tgt), comparisons={str(c): dips(comp_pts[c]) for c in comps})
    tdev = np.array([p_[1] for p_ in tgt])
    tdev = tdev - np.median(tdev)
    summ["single_plate_dips"]["target_points_gt0p5"] = [
        dict(year=round(float(p_[0]), 3), dmag=round(float(d_), 3), rms=round(float(p_[2]), 3), series=p_[4],
             exposure=p_[5], n_comp_zp=int(p_[3]), lim=round(float(p_[7]), 2))
        for p_, d_ in zip(tgt, tdev) if d_ > 0.5]

    # Linear trend in mag/century, with a bootstrap error, for the target and every comparison star.
    rng = np.random.default_rng(1)

    def trend(pts):
        t_ = np.array([p_[0] for p_ in pts])
        v_ = np.array([p_[1] for p_ in pts])
        sl = np.polyfit(t_ - 1930, v_, 1)[0] * 100
        bs = []
        for _ in range(2000):
            k_ = rng.integers(0, t_.size, t_.size)
            bs.append(np.polyfit(t_[k_] - 1930, v_[k_], 1)[0] * 100)
        return dict(slope_mag_per_century=round(float(sl), 3), err=round(float(np.std(bs)), 3),
                    span=[round(float(t_.min()), 1), round(float(t_.max()), 1)])
    summ["trend"] = dict(note="positive = fading", target=trend(tgt),
                         comparisons={str(c): trend(comp_pts[c]) for c in comps})
    # first-half vs second-half medians (split at the median epoch of the target's points)
    tsplit = float(np.median(yr))
    summ["trend"]["target_split_year"] = round(tsplit, 1)
    e1, e2 = y[yr < tsplit], y[yr >= tsplit]
    se = lambda v_: 1.2533 * 1.4826 * np.median(np.abs(v_ - np.median(v_))) / np.sqrt(v_.size)
    summ["trend"]["target_late_minus_early"] = dict(dmag=round(float(np.median(e2) - np.median(e1)), 3),
                                                    err=round(float(np.hypot(se(e1), se(e2))), 3),
                                                    n_early=int(e1.size), n_late=int(e2.size))

    # same 5-yr binning for the comparison stars: largest faint excursion each
    comp5 = {}
    for c in comps:
        cy = np.array([p[1] for p in comp_pts[c]])
        cyr = np.array([p[0] for p in comp_pts[c]])
        cy = cy - np.median(cy)
        mx = []
        for lo in range(1885, 1995, 5):
            s = (cyr >= lo) & (cyr < lo + 5)
            if s.sum() >= 5:
                mx.append(float(np.median(cy[s])))
        comp5[str(c)] = round(max(mx), 3) if mx else None
    summ["comparisons_5yr_max_faint"] = comp5

    # non-detections of the target on deep plates where the comparisons are detected
    d = data[target]
    comp_det_keys = {}
    for c in comps:
        for k in data[c]["key"][data[c]["det"]]:
            comp_det_keys[k] = comp_det_keys.get(k, 0) + 1
    deep = d["narrow"] & (~d["det"]) & np.isfinite(d["lim"]) & (d["lim"] >= bref[target] + DEPTH_MARGIN) & \
        np.array([comp_det_keys.get(k, 0) >= 3 for k in d["key"]])
    summ["target_nondetections_on_deep_plates"] = int(deep.sum())
    summ["target_nondetections_on_deep_plates_list"] = [
        dict(year=round(float(a), 3), key=str(k), lim=round(float(l), 2), n_comp_detected=int(comp_det_keys.get(k, 0)))
        for a, k, l in zip(d["yr"][deep], d["key"][deep], d["lim"][deep])]
    # same test for each comparison star (its own median)
    cnd = {}
    for c in comps:
        dc = data[c]
        others = {}
        for o in comps + [target]:
            if o == c:
                continue
            for k in data[o]["key"][data[o]["det"]]:
                others[k] = others.get(k, 0) + 1
        dp = dc["narrow"] & (~dc["det"]) & np.isfinite(dc["lim"]) & (dc["lim"] >= bref[c] + DEPTH_MARGIN) & \
            np.array([others.get(k, 0) >= 3 for k in dc["key"]])
        cnd[str(c)] = int(dp.sum())
    summ["comparison_nondetections_on_deep_plates"] = cnd
    # plates deep enough to see a 0.3 mag fade of the target (lim >= median + 0.3 + 0.5 margin)
    summ["n_target_points_on_plates_deep_for_0p3_fade"] = int(sum(p[7] >= med[target] + 0.3 for p in tgt))
    summ["target_series_counts"] = {s: int(n) for s, n in zip(*np.unique([p[4] for p in tgt], return_counts=True))}

    # Anomaly census on very deep plates. For every star (target and comparisons): plates of series with
    # scale <= MAX_SCALE whose local limit is >= its DASCH median + 1.0 mag and on which >= 3 of the
    # other stars are detected. An anomaly is a non-detection, or a detection (any flags; magcal_magdep
    # as calibrated, no ensemble correction) more than 0.5 mag fainter than the star's median. Flags are
    # ignored here on purpose: a star that is much fainter than normal is often flagged.
    raw = {}
    for r in rows:
        t_ = Table.read(LC / f"lc_{r}.ecsv")
        m_ = col(t_, "magcal_magdep")
        ser = np.asarray(t_["series"]).astype(str)
        raw[r] = dict(m=m_, lim=col(t_, "limiting_mag_local"), yr=np.asarray(t_["time"].jyear, float),
                      key=np.array([f"{a_}{b_}_{c_}_{d_}" for a_, b_, c_, d_ in
                                    zip(t_["series"], t_["platenum"], t_["mosnum"], t_["solnum"])]),
                      af=np.asarray(t_["aflags"].filled(0) if hasattr(t_["aflags"], "filled") else t_["aflags"]).astype(np.int64),
                      scale=np.array([SERIES[x].plate_scale if x in SERIES else np.inf for x in ser]),
                      date=[x.iso[:10] for x in t_["time"]])
    census = {}
    for r in rows:
        d_ = raw[r]
        cnt = {}
        for o in rows:
            if o != r:
                for k_ in raw[o]["key"][np.isfinite(raw[o]["m"])]:
                    cnt[k_] = cnt.get(k_, 0) + 1
        sel = (d_["scale"] <= MAX_SCALE) & np.isfinite(d_["lim"]) & (d_["lim"] >= med[r] + 1.0) & \
            np.array([cnt.get(k_, 0) >= 3 for k_ in d_["key"]])
        an = sel & (~np.isfinite(d_["m"]) | (d_["m"] - med[r] > 0.5))
        census[r] = dict(plates=int(sel.sum()), anomalies=int(an.sum()),
                         anomaly_years=[round(float(v), 3) for v in d_["yr"][an]], sel_years=d_["yr"][sel])
    n_c = sum(census[c]["plates"] for c in comps)
    a_c = sum(census[c]["anomalies"] for c in comps)
    rate = a_c / max(n_c, 1)
    nt, at = census[target]["plates"], census[target]["anomalies"]
    from math import exp, factorial
    lam = nt * rate
    p_pois = 1 - sum(exp(-lam) * lam**j / factorial(j) for j in range(at))
    ay = np.array(census[target]["anomaly_years"])
    span = float(ay.max() - ay.min()) if ay.size > 1 else 0.0
    rng2 = np.random.default_rng(2)
    sy = census[target]["sel_years"]
    hits = 0
    NMC = 100000
    for _ in range(NMC):
        pick = rng2.choice(sy, size=max(at, 1), replace=False)
        hits += (pick.max() - pick.min()) <= span
    summ["deep_plate_anomalies"] = dict(
        rule="plates with local limit >= star's DASCH median + 1.0 mag and >= 3 other stars detected; anomaly = "
             "non-detection or a detection (any flags) > 0.5 mag fainter than the star's median",
        target=dict(plates=nt, anomalies=at, years=census[target]["anomaly_years"]),
        comparisons={str(c): dict(plates=census[c]["plates"], anomalies=census[c]["anomalies"],
                                  years=census[c]["anomaly_years"]) for c in comps},
        comparison_rate_per_plate=round(rate, 4), comparison_plates=n_c, comparison_anomalies=a_c,
        target_expected=round(lam, 2), poisson_chance_of_at_least_this_many=round(float(p_pois), 4),
        target_anomaly_span_yr=round(span, 3),
        chance_random_anomalies_within_this_span=round(hits / NMC, 5),
        monte_carlo_draws=NMC)

    # The 1950 episode: every target entry in 1949.0-1951.6 on series with scale <= MAX_SCALE and local
    # limit >= target median + 0.5, with the 37" neighbour and the number of comparison detections.
    nbf = sorted(LC.glob("nb_*.ecsv"))
    nbd = None
    if nbf:
        tn = Table.read(nbf[0])
        nbm = col(tn, "magcal_magdep")
        nbk = np.array([f"{a_}{b_}_{c_}_{d_}" for a_, b_, c_, d_ in zip(tn["series"], tn["platenum"], tn["mosnum"], tn["solnum"])])
        nbB = float(Table.read(LC / "neighbour.csv")["apass_B"][0])
        nbd = dict(zip(nbk, nbm))
        good_nb = np.isfinite(nbm)
        nb_med = float(np.median(nbm[good_nb]))
    d_ = raw[target]
    ep = (d_["yr"] >= 1949.0) & (d_["yr"] < 1951.6) & (d_["scale"] <= MAX_SCALE) & np.isfinite(d_["lim"]) & \
        (d_["lim"] >= med[target] + 0.5)
    cnt = {}
    for o in comps:
        for k_ in raw[o]["key"][np.isfinite(raw[o]["m"])]:
            cnt[k_] = cnt.get(k_, 0) + 1
    eplist = []
    for i in np.where(ep)[0]:
        k_ = d_["key"][i]
        zs = [dev[c][k_] for c in comps if k_ in dev[c]]
        m_ = d_["m"][i]
        rec = dict(year=round(float(d_["yr"][i]), 3), date=d_["date"][i], exposure=str(k_),
                   lim=round(float(d_["lim"][i]), 2), n_comp_detected=int(cnt.get(k_, 0)),
                   detected=bool(np.isfinite(m_)))
        if np.isfinite(m_):
            rec["dmag_raw"] = round(float(m_ - med[target]), 3)
            rec["dmag_zp"] = round(float(m_ - med[target] - np.median(zs)), 3) if len(zs) >= 3 else None
            rec["aflags"] = int(d_["af"][i])
            rec["passes_adopted_cut"] = bool((d_["af"][i] & BAD_A) == 0)
        else:
            rec["fainter_than_mag"] = round(float(d_["lim"][i] - med[target]), 2)
        if nbd is not None:
            v = nbd.get(k_, np.nan)
            rec["neighbour_dmag_raw"] = None if not np.isfinite(v) else round(float(v - nb_med), 3)
        eplist.append(rec)
    summ["episode_1950"] = dict(window="1949.0-1951.6", plates=eplist,
                                neighbour_median=round(nb_med, 3) if nbd is not None else None)

    with open(HERE / f"dasch_lightcurve{SUFFIX}.csv", "w") as f:
        f.write("star_row,role,year,dmag_corrected,magcal_magdep,magcal_magdep_rms,n_comp_zp,series,exposure\n")
        for r, pts in [(target, tgt)] + [(c, comp_pts[c]) for c in comps]:
            o = off if r == target else 0.0
            for yr_, dm, rms, n, s, k, m, lim in pts:
                f.write(f"{r},{'target' if r == target else 'comparison'},{yr_:.4f},{dm - o:.3f},{m:.3f},{rms:.3f},{n},{s},{k}\n")
    (HERE / f"dasch_summary{SUFFIX}.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: v for k, v in summ.items() if k not in ("target_bins", "target_nondetections_on_deep_plates_list")}, indent=1))


if __name__ == "__main__":
    main()
