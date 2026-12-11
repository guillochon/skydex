"""DASCH century light curve of ASASSN-21js with ensemble zero-point correction from comparison stars.

Inputs: dasch_lc/stars.csv and dasch_lc/lc_<row>.ecsv written by dasch_fetch.py (daschlab 1.1, APASS refcat).

Quality cuts on each detection (DASCH magcal_magdep calibration):
  - finite magcal_magdep and magcal_magdep_rms, reject == 0
  - none of the AFLAGS listed at BAD_A below (daschlab's standard rejections plus date, defect,
    multiple-exposure and blend flags)
  - magcal_magdep_rms <= 0.5 mag where it is given
  - plate series with plate scale <= 210"/mm only (see MAX_SCALE)
Checks: DASCH_CUT=loose|strict and DASCH_RAW=1 (see below) write *_loose, *_strict and *_raw outputs.
Ensemble correction: on each plate exposure (series, platenum, mosnum, solnum), the median of the
comparison stars' deviations from their own long-term medians is subtracted from every star. Only
exposures with >= 3 comparison detections are used. Each comparison star is corrected with the
others only (leave-one-out), so it is a fair control for the target.
Non-detections: plates whose local limit is at least 0.5 mag fainter than the target's median and on
which >= 3 comparison stars are detected, but the target is not, count as candidate faint epochs.

Writes dasch_lightcurve.csv (corrected target and comparison points), dasch_summary.json.
The injection test reads asassn_summary.json (run asassn_lc.py first).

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
# SXT_BLEND, REJECTED_BLEND). The blend flags matter here: the target has a B = 12.8 star 30" away, and
# SExtractor's deblending of the pair on the 10-inch Metcalf (mf) plates makes the target look faint.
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
SUFFIX = ("" if CUT == "adopted" else "_" + CUT) + ("_raw" if RAW else "")
# Blending: Gaia DR3 lists a B = 12.8 star 30" west of the target and a B = 10.4 star 60" away. On the
# patrol and meteor cameras (plate scale 395-1446"/mm: am, ak, ax, bi, dsb, dsr, dsy, rb) these merge
# with the target and DASCH mostly fails to detect it there. Only the narrow-field telescopes with plate
# scale <= 210"/mm (a, b, br, mf, x, ...) are used, for the target and the comparison stars alike.
from daschlab.series import SERIES
MAX_SCALE = 210.0


def col(t, name, dtype=float):
    c = t[name]
    return np.asarray(c.filled(np.nan) if hasattr(c, "filled") else c, dtype)


def load(row):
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
    good = det & ~(rms > MAX_RMS) & ((af & BAD_A) == 0) & (rej == 0)
    return dict(m=m, rms=rms, lim=lim, yr=yr, key=key, det=det, good=good, narrow=narrow,
                series=np.asarray(t["series"]).astype(str), aflags=af)


def main():
    stars = Table.read(LC / "stars.csv")
    rows = list(stars["row"])
    roles = list(stars["role"])
    data = {r: load(r) for r in rows}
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

    # Injection: the 2021 ASAS-SN g-band event (half-year medians from asassn_summary.json, starting
    # 2021.0) added to the target's DASCH points at start epochs 1886.0-1985.0 in steps of 0.25 yr,
    # at full and at half depth. Recovered if a flagged 1-yr bin starts within [start - 1, start + 6].
    asn = json.loads((HERE / "asassn_summary.json").read_text())
    tmpl = [(h["start"] - 2021.0, h["dmag"]) for h in asn["g_halfyear"] if h["start"] >= 2021.0]
    tt = np.array([a for a, _ in tmpl])
    td = np.array([d for _, d in tmpl])

    def profile(dt):
        k = np.floor(dt / 0.5).astype(int)
        out = np.zeros_like(dt)
        ok = (dt >= 0) & (k < len(td))
        out[ok] = td[k[ok]]
        return out

    inj = {}
    for scale in (1.0, 0.5):
        rec, tot, rec_cov, tot_cov = 0, 0, 0, 0
        for t0 in np.arange(1886.0, 1985.01, 0.25):
            yi = y + scale * profile(yr - t0)
            fl = [a for a, b, e, f in flagged(yr, yi) if f and t0 - 1 <= a <= t0 + 6]
            n_in = int(np.sum((yr >= t0) & (yr < t0 + 2.5)))
            tot += 1
            rec += bool(fl)
            if n_in >= 20:  # epochs with >= 20 good points in the first 2.5 yr of the event
                tot_cov += 1
                rec_cov += bool(fl)
        inj[f"depth_x{scale}"] = dict(peak_halfyear_dmag=round(float(scale * td.max()), 3), trials=tot,
                                      recovered=rec, fraction=round(rec / tot, 3),
                                      trials_well_sampled=tot_cov, recovered_well_sampled=rec_cov,
                                      fraction_well_sampled=round(rec_cov / max(tot_cov, 1), 3))
    summ["injection"] = inj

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
    deep = d["narrow"] & (~d["det"]) & np.isfinite(d["lim"]) & (d["lim"] >= med[target] + 0.5) & \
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
        dp = dc["narrow"] & (~dc["det"]) & np.isfinite(dc["lim"]) & (dc["lim"] >= med[c] + 0.5) & \
            np.array([others.get(k, 0) >= 3 for k in dc["key"]])
        cnd[str(c)] = int(dp.sum())
    summ["comparison_nondetections_on_deep_plates"] = cnd
    # plates deep enough to see a 0.3 mag fade of the target (lim >= median + 0.3 + 0.5 margin)
    summ["n_target_points_on_plates_deep_for_0p3_fade"] = int(sum(p[7] >= med[target] + 0.3 for p in tgt))
    summ["target_series_counts"] = {s: int(n) for s, n in zip(*np.unique([p[4] for p in tgt], return_counts=True))}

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
