"""What DASCH can say about Gaia DR4 6847340813826419200.

Reads dasch_target_lc.csv (written by dasch_query.py; APASS refcat entry 0.16 arcsec from the Gaia position,
DASCH reference magnitude 17.27) and the comparison-star light curves in <session_dir>/lightcurves/.
Counts plates by local limiting magnitude, lists the plates deep enough to reach the star (limit fainter
than 17.27) and whether the star was detected on each, and lists all detections with their flags.
Writes dasch_analysis.json and dasch_lightcurve_points.csv (detections and limits on plates with
limit > 15.5, relative to 17.27; positive = fainter).

    uv run --no-project -q --with astropy,numpy python dasch_analysis.py <session_dir>
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table
from astropy.time import Time

HERE = Path(__file__).resolve().parent
REF = 17.27


def col(t, k):
    c = t[k]
    try:
        return np.asarray(c.filled(np.nan), float)
    except AttributeError:
        return np.asarray(c, float)


def load(path, fmt):
    t = Table.read(path, format=fmt)
    jd = col(t, "time") if fmt == "ascii.csv" else np.asarray(Time(t["time"]).jd, float)
    return t, jd, col(t, "magcal_magdep"), col(t, "limiting_mag_local")


def main():
    sess = Path(sys.argv[1])
    t, jd, mag, lim = load(HERE / "dasch_target_lc.csv", "ascii.csv")
    yr = Time(jd, format="jd").decimalyear
    det = np.isfinite(mag)
    out = dict(dasch_reference_mag=REF, n_plates=int(len(t)), n_detections=int(det.sum()),
               year_range=[round(float(np.nanmin(yr)), 1), round(float(np.nanmax(yr)), 1)],
               limiting_mag_local_percentiles_10_50_90_99=[round(float(v), 2) for v in
                                                          np.nanpercentile(lim, [10, 50, 90, 99])])
    for thr in (15.0, 16.0, 16.77, 17.0, 17.27, 17.57):
        out[f"n_limit_fainter_than_{thr}"] = int((lim > thr).sum())
    deep = np.where(lim > REF)[0]
    out["deep_plates"] = [dict(series=str(t["series"][k]), platenum=int(t["platenum"][k]),
                               year=round(float(yr[k]), 3), limit=round(float(lim[k]), 2),
                               mag=None if not det[k] else round(float(mag[k]), 2),
                               aflags=None if not det[k] else int(t["aflags"][k]))
                          for k in deep]
    out["detections"] = [dict(series=str(t["series"][k]), platenum=int(t["platenum"][k]),
                              year=round(float(yr[k]), 3), mag=round(float(mag[k]), 2),
                              rms=round(float(col(t, "magcal_magdep_rms")[k]), 2), limit=round(float(lim[k]), 2),
                              aflags=int(t["aflags"][k]), bflags=int(t["bflags"][k]))
                         for k in np.where(det)[0]]
    print(json.dumps({k: v for k, v in out.items() if k not in ("detections", "deep_plates")}, indent=1))
    for d in out["deep_plates"]:
        print("deep:", d)
    for d in out["detections"]:
        print("det:", d)

    # comparison stars: detections brighter than their reference magnitude by > 1 mag are spurious
    rc = Table.read(sess / "refcat.ecsv")
    comps = []
    for f in sorted((sess / "lightcurves").glob("*.ecsv")):
        c, _, m, l = load(f, "ascii.ecsv")
        name = f.stem
        k = [i for i, r in enumerate(rc["ref_text"]) if str(r).replace(" ", "_") == name or name in str(r)]
        ref = float(rc["stdmag"][k[0]]) if k else np.nan
        if name == "S33300205211":  # the target itself
            continue
        dm = m[np.isfinite(m)] - ref
        comps.append(dict(name=name, refmag=round(ref, 2), n=len(c), n_det=int(np.isfinite(m).sum()),
                          n_limit_fainter_than_ref=int((l > ref).sum()),
                          n_det_on_those=int((np.isfinite(m) & (l > ref) & (np.abs(m - ref) < 0.75)).sum()),
                          n_det_brighter_by_1mag=int((dm < -1).sum()),
                          n_limit_within_0p5_of_ref=int((l > ref - 0.5).sum()),
                          n_det_within_0p75_of_ref=int((np.abs(dm) < 0.75).sum()),
                          median_det_minus_ref=round(float(np.median(dm)), 2) if dm.size else None))
        print("comp:", comps[-1])
    out["comparison_stars"] = comps
    tgt_dm = mag[det] - REF
    out["target_n_det_brighter_by_1mag"] = int((tgt_dm < -1).sum())
    out["target_n_det_on_plates_limit_fainter_than_ref"] = int((det & (lim > REF) & (np.abs(mag - REF) < 0.75)).sum())
    print("target: detections within 0.75 mag on the", int((lim > REF).sum()), "plates with limit > ref:",
          out["target_n_det_on_plates_limit_fainter_than_ref"])
    out["target_n_limit_within_0p5_of_ref"] = int((lim > REF - 0.5).sum())
    out["target_n_det_within_0p75_of_ref"] = int((np.abs(tgt_dm) < 0.75).sum())
    out["target_det_within_0p75_of_ref"] = [round(float(v), 2) for v in mag[det][np.abs(tgt_dm) < 0.75]]
    print("target: plates with limit > ref-0.5:", out["target_n_limit_within_0p5_of_ref"],
          "detections within 0.75 mag of ref:", out["target_n_det_within_0p75_of_ref"], out["target_det_within_0p75_of_ref"])
    (HERE / "dasch_analysis.json").write_text(json.dumps(out, indent=1))

    with open(HERE / "dasch_lightcurve_points.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["year", "kind", "dmag", "err", "series", "platenum"])
        for k in np.where(det | (lim > 15.5))[0]:
            if det[k]:
                w.writerow([round(float(yr[k]), 4), "detection", round(float(mag[k] - REF), 3),
                            round(float(col(t, "magcal_magdep_rms")[k]), 3), t["series"][k], int(t["platenum"][k])])
            else:
                w.writerow([round(float(yr[k]), 4), "limit", round(float(lim[k] - REF), 3), "", t["series"][k],
                            int(t["platenum"][k])])


if __name__ == "__main__":
    main()
