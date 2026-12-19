"""DASCH coverage of HSC 44261340 (NGC 3621): exposures with an APASS photometric solution, their local
limiting magnitudes (DASCH 'lim_mag_apass', photographic B) and the absolute-magnitude limit each sets on a
point-source outburst (mu = 29.11, A_B = 0.29). These are nominal: at Harvard plate resolution the star
sits inside NGC 3621's light (B_T ~ 10.3), so a point source would also have to stand out from the galaxy.
Also lists APASS refcat entries within 3' (which ones DASCH measures at or near the galaxy).
Run: uv run --no-project -q --with daschlab,psutil python dasch_coverage.py
"""
import json
from pathlib import Path
import numpy as np
import daschlab
from astropy.coordinates import SkyCoord
from astropy.time import Time

try:
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:
    pass
HERE = Path(__file__).resolve().parent
T = SkyCoord(169.553735, -32.828286, unit="deg")
s = daschlab.open_session(str(HERE / "dasch_sess"))
s.select_target(coords=T)
s.select_refcat("apass")
ex = s.exposures()
lim = np.asarray(ex["lim_mag_apass"].filled(np.nan) if hasattr(ex["lim_mag_apass"], "filled") else ex["lim_mag_apass"], float)
rej = np.asarray(ex["reject"], int)
dates = ex["obs_date"]
yr = np.array([d.decimalyear if d is not None and not np.ma.is_masked(d) else np.nan for d in
               (Time(dates).filled(Time("2100-01-01")) if hasattr(Time(dates), "filled") else Time(dates))], float)
ok = np.isfinite(lim) & (rej == 0) & (yr < 2050)
print("exposures", len(ex), "with photometric solution", ok.sum(), "years", np.nanmin(yr[ok]), np.nanmax(yr[ok]))
L = lim[ok]; Y = yr[ok]; S = np.asarray(ex["series"])[ok]
q = np.percentile(L, [10, 50, 90, 99])
print("lim_mag_apass percentiles 10/50/90/99:", q)
out = dict(n_exposures=int(len(ex)), n_calibrated=int(ok.sum()),
           years=[round(float(Y.min()), 2), round(float(Y.max()), 2)],
           lim_percentiles={k: round(float(v), 2) for k, v in zip(["p10", "p50", "p90", "p99"], q)},
           absmag_limit_percentiles={k: round(float(v - 29.11 - 0.29), 2) for k, v in zip(["p10", "p50", "p90", "p99"], q)},
           by_decade={}, deepest=[], by_series={})
for d0 in range(1880, 1990, 10):
    m = (Y >= d0) & (Y < d0 + 10)
    if m.any():
        out["by_decade"][f"{d0}s"] = dict(n=int(m.sum()), median_lim=round(float(np.median(L[m])), 2),
                                          deepest=round(float(L[m].max()), 2),
                                          n_deeper_than_15=int((L[m] > 15).sum()))
        print(d0, out["by_decade"][f"{d0}s"])
for k in np.unique(S):
    m = S == k
    out["by_series"][str(k)] = dict(n=int(m.sum()), median_lim=round(float(np.median(L[m])), 2))
for k in np.argsort(-L)[:15]:
    out["deepest"].append(dict(series=str(S[k]), year=round(float(Y[k]), 3), lim=round(float(L[k]), 2)))
print(out["deepest"][:8])
# fraction of time covered: years with >= 1 exposure deeper than 15
yrs = np.unique(np.floor(Y[L > 15]))
out["years_with_lim_gt_15"] = int(len(yrs))
rc = s.refcat()
sep = rc["pos"].separation(T).arcsec
near = [dict(ref=str(rc[i]["ref_text"]), sep_arcsec=round(float(sep[i]), 1),
             B=round(float(rc[i]["stdmag"]), 2) if not np.ma.is_masked(rc[i]["stdmag"]) else None,
             n_matches=int(rc[i]["num_matches"])) for i in np.argsort(sep) if sep[i] < 180]
out["refcat_within_3arcmin"] = near
print("refcat within 3':", near)
(HERE / "dasch_coverage.json").write_text(json.dumps(out, indent=1))
