"""DASCH light curves of the four stars, with an ensemble zero-point from comparison stars, dip and trend limits.

Adapted from the ASASSN-21js century-plates follow-up (dasch_analysis.py there).
Inputs: dasch_lc/<star>/stars.csv and lc_<row>.ecsv from dasch_fetch.py (daschlab 1.1, APASS refcat).

Quality cuts on each detection (DASCH magcal_magdep calibration):
  - finite magcal_magdep and magcal_magdep_rms, reject == 0, magcal_magdep_rms <= 0.5 mag
  - none of the AFLAGS in BAD_A (daschlab's standard rejections plus date, defect, multiple-exposure and
    blend flags)
  - plate series with plate scale <= 210"/mm (the narrow-field telescopes)
  - the plate's local limiting magnitude is at least 0.5 mag fainter than the star's median (DEEP), so
    that the star sits well above the plate limit and a 0.5 mag fade would still be measured or show
    up as a missing detection. The same rule (with each comparison star's own median) applies to the
    comparison stars.
Ensemble correction: on each plate exposure, the median of the comparison stars' deviations from their
own medians is subtracted. Exposures with fewer than 3 comparison detections are dropped. Each
comparison star is corrected with the others only, so it is a fair control.

Limits computed for each star:
  - robust scatter and the fractions of single plates > 0.3 and > 0.5 mag fainter than the median,
    for the star and its comparison stars
  - event search: 1-yr and 5-yr bins (>= 5 plates) flagged if the median is > 0.1 mag faint and > 3 sigma;
    the comparison stars give the false-alarm rate per bin
  - injection: a fade of depth D added to every plate in one calendar bin (1 yr or 5 yr); D90 is the
    smallest depth (0.05 mag steps) flagged in at least 90% of the bins with >= 5 plates
  - long-term trend: a weighted straight line through the 5-yr medians (error scaled up by
    sqrt(chi2/dof) when above 1), compared to the comparison stars' slopes
  - missing detections: plates whose local limit is >= 0.5 mag fainter than the star's median, on which
    >= 3 comparison stars are detected but the star is not
Writes dasch_lightcurve.csv and dasch_summary.json (check: DASCH_MAX_SCALE=5000 writes *_allseries).

Run: uv run --no-project -q --with numpy,astropy,daschlab python dasch_analysis.py
"""
import json
from math import comb
from pathlib import Path

import numpy as np
from astropy.table import Table
from daschlab.series import SERIES

from targets import TARGETS

HERE = Path(__file__).resolve().parent
STD = 64 | 2048 | 4096 | 8192 | 32768 | 512 | 256 | 1024 | 33554432 | 536870912
BLEND = 1048576 | 2097152 | 4194304 | 67108864 | 134217728
BAD_A = STD | BLEND
BIN_DRAD_UNKNOWN = 32768  # part of STD; see RELAX_IF_FEWER
# J0528+7810 (dec +78): every narrow-field detection of the star and of its comparison stars carries
# BIN_DRAD_UNKNOWN (no measured radial-distortion correction for its spatial bin), so the adopted cut
# leaves no points. If the adopted cut leaves fewer than RELAX_IF_FEWER points, the analysis is
# repeated with that one flag allowed, for the star and its comparison stars alike, and the summary
# says so (cut = "relaxed_bin_drad").
RELAX_IF_FEWER = 20
MAX_RMS = 0.5
import os
MAX_SCALE = float(os.environ.get("DASCH_MAX_SCALE", 210.0))
# Check: DASCH_MAX_SCALE=5000 also keeps the wide-field patrol and meteor cameras (plate scale up to
# 1446"/mm), where neighbours within about 1' merge with the star. Outputs get the suffix _allseries.
SUFFIX = "" if MAX_SCALE == 210.0 else "_allseries"
DEEP = 0.5
DEPTHS = np.round(np.arange(0.05, 1.501, 0.05), 2)


def col(t, name, dtype=float):
    c = t[name]
    return np.asarray(c.filled(np.nan) if hasattr(c, "filled") else c, dtype)


def load(star, row, bad_a=BAD_A):
    t = Table.read(HERE / "dasch_lc" / star / f"lc_{row}.ecsv")
    m = col(t, "magcal_magdep")
    rms = col(t, "magcal_magdep_rms")
    lim = col(t, "limiting_mag_local")
    af = np.asarray(t["aflags"]).astype(np.int64)
    rej = np.asarray(t["reject"]).astype(np.int64)
    yr = np.asarray(t["time"].jyear, float)
    series = np.asarray(t["series"]).astype(str)
    key = np.array([f"{s}{p}_{mo}_{so}" for s, p, mo, so in zip(series, t["platenum"], t["mosnum"], t["solnum"])])
    narrow = np.array([SERIES[x].plate_scale <= MAX_SCALE if x in SERIES else False for x in series])
    det = np.isfinite(m)
    good = det & narrow & ~(rms > MAX_RMS) & ((af & bad_a) == 0) & (rej == 0)
    return dict(m=m, rms=rms, lim=lim, yr=yr, key=key, det=det, good=good, narrow=narrow, series=series,
                n_rows=len(t))


def binned(yr, y, w, nmin=5):
    out = []
    for lo in range(1880, 1995, w):
        s = (yr >= lo) & (yr < lo + w)
        if s.sum() >= nmin:
            v = y[s]
            sig = 1.4826 * np.median(np.abs(v - np.median(v)))
            e = 1.2533 * max(sig, 0.05) / np.sqrt(s.sum())
            med = float(np.median(v))
            out.append(dict(start=lo, end=lo + w, n=int(s.sum()), median=round(med, 3), err=round(float(e), 3),
                            flagged=bool(med > 0.1 and med > 3 * e)))
    return out


def trend(bins):
    if len(bins) < 3:
        return None
    t = np.array([(b["start"] + b["end"]) / 2 for b in bins]) - 1940
    y = np.array([b["median"] for b in bins])
    w = 1 / np.array([b["err"] for b in bins]) ** 2
    A = np.c_[np.ones(t.size), t]
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    sol = cov @ A.T @ (w * y)
    chi2 = float(np.sum(w * (y - A @ sol) ** 2))
    dof = t.size - 2
    scale = max(1.0, np.sqrt(chi2 / dof)) if dof > 0 else 1.0
    return dict(slope_mag_per_century=round(float(sol[1] * 100), 3),
                slope_err_mag_per_century=round(float(np.sqrt(cov[1, 1]) * scale * 100), 3),
                chi2=round(chi2, 2), dof=int(dof), n_bins=int(t.size))


def d90(yr, y, w):
    """Smallest injected fade depth flagged in >= 90% of the calendar bins of width w with >= 5 plates."""
    y = y - np.median(y)
    res = {}
    for d in DEPTHS:
        rec = tot = 0
        for lo in range(1880, 1995, w):
            s = (yr >= lo) & (yr < lo + w)
            if s.sum() < 5:
                continue
            yi = y.copy()
            yi[s] += d  # the fade is not re-centred: the long-term median moves by at most a few plates
            yi = yi - np.median(yi)
            v = yi[s]
            sig = 1.4826 * np.median(np.abs(v - np.median(v)))
            e = 1.2533 * max(sig, 0.05) / np.sqrt(s.sum())
            tot += 1
            rec += bool(np.median(v) > 0.1 and np.median(v) > 3 * e)
        res[float(d)] = rec / tot if tot else np.nan
    ok = [d for d, f in res.items() if f >= 0.9]
    return (min(ok) if ok else None), {f"{d:.2f}": round(f, 3) for d, f in res.items()}


def stats(y):
    y = y - np.median(y)
    return dict(n=int(y.size), robust_sigma=round(float(1.4826 * np.median(np.abs(y))), 3),
                frac_fainter_0p3=round(float(np.mean(y > 0.3)), 4), frac_fainter_0p5=round(float(np.mean(y > 0.5)), 4))


def analyse(star, bad_a=BAD_A):
    stars = Table.read(HERE / "dasch_lc" / star / "stars.csv")
    rows = list(stars["row"])
    target = rows[list(stars["role"]).index("target")]
    comps = [r for r in rows if r != target]
    data = {r: load(star, r, bad_a) for r in rows}
    med = {r: float(np.median(data[r]["m"][data[r]["good"]])) for r in rows}
    for r in rows:  # keep only plates that reach DEEP mag below the star's median
        data[r]["use"] = data[r]["good"] & (data[r]["lim"] >= med[r] + DEEP)
    med = {r: float(np.median(data[r]["m"][data[r]["use"]])) for r in rows}
    dev = {r: dict(zip(data[r]["key"][data[r]["use"]], data[r]["m"][data[r]["use"]] - med[r])) for r in rows}

    def corrected(r, use):
        d = data[r]
        out = []
        for k, m, rms, yr, s in zip(d["key"][d["use"]], d["m"][d["use"]], d["rms"][d["use"]], d["yr"][d["use"]],
                                    d["series"][d["use"]]):
            zs = [dev[c][k] for c in use if k in dev[c]]
            if len(zs) >= 3:
                out.append((yr, m - med[r] - float(np.median(zs)), rms, len(zs), s, k, m))
        return out

    pts = {target: corrected(target, comps)}
    for c in comps:
        pts[c] = corrected(c, [x for x in comps if x != c])
    d = data[target]
    tb = TARGETS[star]["b"]
    summ = dict(star=star, cut="adopted" if bad_a == BAD_A else "relaxed_bin_drad", gaia_synthetic_B=tb, target_row=int(target),
                target_ref_text=str(stars["ref_text"][rows.index(target)]),
                target_isolated_apass_40arcsec=bool(stars["isolated"][rows.index(target)]),
                n_plates_in_dasch_lightcurve=int(d["n_rows"]),
                n_plates_limit_fainter_than_gaia_B=int(np.sum(d["lim"] >= tb)),
                n_plates_limit_fainter_than_gaia_B_plus_0p5=int(np.sum(d["lim"] >= tb + 0.5)),
                n_detections=int(d["det"].sum()), n_detections_narrow_field=int((d["det"] & d["narrow"]).sum()),
                n_good=int(d["good"].sum()), n_good_deep=int(d["use"].sum()), target_median_B=round(med[target], 3))
    yr = np.array([p[0] for p in pts[target]])
    y = np.array([p[1] for p in pts[target]])
    off = float(np.median(y))
    y = y - off
    summ["n_points_final"] = int(y.size)
    summ["years"] = [round(float(yr.min()), 2), round(float(yr.max()), 2)] if y.size else None
    summ["target"] = stats(y)
    summ["target_series_counts"] = {s: int(n) for s, n in zip(*np.unique([p[4] for p in pts[target]], return_counts=True))}
    summ["n_years_with_ge5_points"] = int(sum(1 for b in binned(yr, y, 1)))

    summ["comparisons"] = {}
    for c in comps:
        cy = np.array([p[1] for p in pts[c]])
        cyr = np.array([p[0] for p in pts[c]])
        if cy.size < 10:
            summ["comparisons"][str(c)] = dict(n=int(cy.size))
            continue
        s = stats(cy)
        s.update(apass_B=float(stars["apass_B"][rows.index(c)]), apass_BV=float(stars["apass_BV"][rows.index(c)]),
                 sep_arcmin=float(stars["sep_arcmin"][rows.index(c)]),
                 trend=trend(binned(cyr, cy - np.median(cy), 5)),
                 bins1_flagged=sum(b["flagged"] for b in binned(cyr, cy - np.median(cy), 1)),
                 bins1=len(binned(cyr, cy - np.median(cy), 1)),
                 bins5_flagged=sum(b["flagged"] for b in binned(cyr, cy - np.median(cy), 5)),
                 bins5=len(binned(cyr, cy - np.median(cy), 5)))
        summ["comparisons"][str(c)] = s
    cs = [v for v in summ["comparisons"].values() if "robust_sigma" in v]
    summ["comparison_summary"] = dict(
        n_used=len(cs),
        robust_sigma_range=[min(v["robust_sigma"] for v in cs), max(v["robust_sigma"] for v in cs)],
        robust_sigma_median=round(float(np.median([v["robust_sigma"] for v in cs])), 3),
        frac_fainter_0p3_range=[min(v["frac_fainter_0p3"] for v in cs), max(v["frac_fainter_0p3"] for v in cs)],
        frac_fainter_0p3_median=round(float(np.median([v["frac_fainter_0p3"] for v in cs])), 4),
        frac_fainter_0p5_range=[min(v["frac_fainter_0p5"] for v in cs), max(v["frac_fainter_0p5"] for v in cs)],
        slope_range_mag_per_century=[min((v["trend"]["slope_mag_per_century"] for v in cs if v["trend"]), default=None),
                                     max((v["trend"]["slope_mag_per_century"] for v in cs if v["trend"]), default=None)],
        n_with_trend=sum(1 for v in cs if v["trend"]),
        slope_rms_mag_per_century=round(float(np.std([v["trend"]["slope_mag_per_century"] for v in cs if v["trend"]])), 3)
        if any(v["trend"] for v in cs) else None
    ) if cs else {}

    summ["bins"] = {}
    for w in (1, 5):
        b = binned(yr, y, w)
        nbins = sum(v[f"bins{w}"] for v in cs)
        nflag = sum(v[f"bins{w}_flagged"] for v in cs)
        pfa = nflag / max(nbins, 1)
        k = sum(x["flagged"] for x in b)
        dd, curve = d90(yr, y, w)
        summ["bins"][f"{w}yr"] = dict(
            n_bins=len(b), flagged=[x for x in b if x["flagged"]],
            faintest=max(b, key=lambda x: x["median"]) if b else None,
            brightest=min(b, key=lambda x: x["median"]) if b else None,
            comparison_bins=nbins, comparison_bins_flagged=nflag, comparison_false_alarm_per_bin=round(pfa, 4),
            chance_of_this_many_flagged=round(sum(comb(len(b), j) * pfa**j * (1 - pfa)**(len(b) - j)
                                                  for j in range(k, len(b) + 1)), 3) if b else None,
            fade_depth_flagged_in_90pct_of_bins=dd, injection_recovery=curve, medians=b)
    summ["trend"] = trend(binned(yr, y, 5))

    # missing detections on plates that reach DEEP below the star's median
    others = {}
    for c in comps:
        for k in data[c]["key"][data[c]["det"]]:
            others[k] = others.get(k, 0) + 1
    miss = d["narrow"] & ~d["det"] & np.isfinite(d["lim"]) & (d["lim"] >= med[target] + DEEP) & \
        np.array([others.get(k, 0) >= 3 for k in d["key"]])
    have = d["narrow"] & d["det"] & np.isfinite(d["lim"]) & (d["lim"] >= med[target] + DEEP) & \
        np.array([others.get(k, 0) >= 3 for k in d["key"]])
    summ["missing"] = dict(n_missing=int(miss.sum()), n_detected_same_rule=int(have.sum()),
                           frac_missing=round(float(miss.sum() / max(miss.sum() + have.sum(), 1)), 4),
                           missing_years=[round(float(v), 2) for v in d["yr"][miss]])
    cm = []
    for c in comps:
        dc = data[c]
        oth = {}
        for o in [x for x in rows if x != c]:
            for k in data[o]["key"][data[o]["det"]]:
                oth[k] = oth.get(k, 0) + 1
        base = dc["narrow"] & np.isfinite(dc["lim"]) & (dc["lim"] >= med[c] + DEEP) & \
            np.array([oth.get(k, 0) >= 3 for k in dc["key"]])
        nm, nh = int((base & ~dc["det"]).sum()), int((base & dc["det"]).sum())
        cm.append(round(nm / max(nm + nh, 1), 4))
    summ["missing"]["comparison_frac_missing"] = cm
    bys = {}
    for sname in np.unique(d["series"][miss | have]):
        k = d["series"] == sname
        bys[str(sname)] = dict(plate_scale=SERIES[sname].plate_scale, missing=int((miss & k).sum()),
                               detected=int((have & k).sum()))
    summ["missing"]["by_series"] = bys
    return summ, [(target, "target", pts[target], off)] + [(c, "comparison", pts[c], 0.0) for c in comps]


def main():
    out = {}
    with open(HERE / f"dasch_lightcurve{SUFFIX}.csv", "w") as f:
        f.write("star,cut,star_row,role,year,dmag_corrected,magcal_magdep,magcal_magdep_rms,n_comp_zp,series,exposure\n")
        for star in TARGETS:
            summ, series = analyse(star)
            if summ["n_points_final"] < RELAX_IF_FEWER:
                adopted_n = summ["n_points_final"]
                summ, series = analyse(star, BAD_A & ~BIN_DRAD_UNKNOWN)
                summ["n_points_final_adopted_cut"] = adopted_n
            out[star] = summ
            for r, role, pts, off in series:
                for yr_, dm, rms, n, s, k, m in pts:
                    f.write(f"{star},{summ['cut']},{r},{role},{yr_:.4f},{dm - off:.3f},{m:.3f},{rms:.3f},{n},{s},{k}\n")
            b1, b5 = summ["bins"]["1yr"], summ["bins"]["5yr"]
            print(f"{star} [{summ['cut']}]: B {summ['gaia_synthetic_B']} DASCH median {summ['target_median_B']}; "
                  f"{summ['n_plates_in_dasch_lightcurve']} plates, limit >= B on {summ['n_plates_limit_fainter_than_gaia_B']}, "
                  f"{summ['n_detections']} detections, {summ['n_points_final']} final points {summ['years']}; "
                  f"sigma {summ['target']['robust_sigma']} (comps {summ['comparison_summary'].get('robust_sigma_range')}); "
                  f"1-yr flagged {len(b1['flagged'])}/{b1['n_bins']} (chance {b1['chance_of_this_many_flagged']}), D90 {b1['fade_depth_flagged_in_90pct_of_bins']}; "
                  f"5-yr flagged {len(b5['flagged'])}/{b5['n_bins']} (chance {b5['chance_of_this_many_flagged']}), D90 {b5['fade_depth_flagged_in_90pct_of_bins']}; "
                  f"trend {summ['trend']}; comp slopes {summ['comparison_summary'].get('slope_range_mag_per_century')}; "
                  f"missing {summ['missing']['n_missing']}/{summ['missing']['n_missing'] + summ['missing']['n_detected_same_rule']} "
                  f"(comps {summ['missing']['comparison_frac_missing']})")
    (HERE / f"dasch_summary{SUFFIX}.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
