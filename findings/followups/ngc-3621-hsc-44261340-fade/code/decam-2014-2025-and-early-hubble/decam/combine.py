"""Combine DECam scene-fit results (scene_fit_results.jsonl): field-star-calibrated present/2003 flux ratio per
frame, frame cuts, and inverse-variance means per season (i, z, Y; r reported separately). Writes decam_results.json."""
import json, numpy as np
R = [json.loads(l) for l in open("scene_fit_results.jsonl")]
def bad(o):
    if o["filter"] == "DECam_g": return "g: star predicted at 0.04 uJy, field-star calibration fails"
    if not (0.4 < o["fwhm_arcsec"] < 1.5): return "PSF fit failed"
    if o["nan_frac_core"] > 0.05: return "masked pixels on the star"
    if o["date"][:7] == "2024-05": return "SN 2024ggi near peak 2' away"
    if "obs_over_pred_cal_err" not in o or not np.isfinite(o["obs_over_pred_cal_err"]) or o["obs_over_pred_cal_err"] <= 0: return "no calibration"
    if o["calib"]["median_ratio_red"] < 0.5: return "field-star calibration < 0.5"
    return None
rows = []
for o in R:
    b = bad(o)
    rows.append(dict(date=o["date"][:10], mjd=o["mjd"], filter=o["filter"], exptime=o["exptime"], fwhm=round(o["fwhm_arcsec"], 2),
                     ratio=o.get("obs_over_pred_cal"), err=o.get("obs_over_pred_cal_err"), lim3_ab=o["lim3_ab"], used=b is None, reason=b))
use = [r for r in rows if r["used"]]
def wmean(sel):
    v = np.array([r["ratio"] for r in sel]); e = np.array([r["err"] for r in sel]); w = 1/e**2
    m = float((v*w).sum()/w.sum()); s = float(1/np.sqrt(w.sum())); chi = float(((v-m)**2*w).sum()/max(len(v)-1, 1))
    return dict(n=len(v), mean=m, err=s, err_scaled=s*max(1, np.sqrt(chi)), chi2nu=chi)
out = dict(frames=rows, by_season={}, by_band={})
for yr in sorted({r["date"][:4] for r in use}):
    for bands in (("DECam_i", "DECam_z", "DECam_Y"), ("DECam_r",)):
        sel = [r for r in use if r["date"][:4] == yr and r["filter"] in bands]
        if sel: out["by_season"][f'{yr} {"/".join(b[-1] for b in bands)}'] = wmean(sel)
for b in ("DECam_r", "DECam_i", "DECam_z", "DECam_Y"):
    sel = [r for r in use if r["filter"] == b]
    if sel: out["by_band"][b] = wmean(sel)
out["all_izY"] = wmean([r for r in use if r["filter"] in ("DECam_i", "DECam_z", "DECam_Y")])
json.dump(out, open("decam_results.json", "w"), indent=1)
print("used %d of %d frames" % (len(use), len(rows)))
for r in rows:
    if not r["used"]: print("  excluded", r["date"], r["filter"], "-", r["reason"])
for k, v in list(out["by_season"].items()) + list(out["by_band"].items()) + [("ALL i/z/Y", out["all_izY"])]:
    print(f'{k:14s} n={v["n"]:2d} present/2003 = {v["mean"]:+.2f} ± {v["err_scaled"]:.2f}  (chi2nu {v["chi2nu"]:.1f})  -> 3sig upper {v["mean"] + 3*v["err_scaled"]:.2f}')

# ---- local-offset correction: subtract the median change at 0.8-4" control positions (same frame, same units) ----
byk = {(o["date"][:10], o["filter"], o["exptime"]): o for o in R}
corr = []
for r in use:
    o = byk[(r["date"], r["filter"], r["exptime"])]
    off = o["local_ctrl_median_uJy"] / o["F_pred_uJy"] / o["calib"]["median_ratio_red"]
    e = float(np.hypot(r["err"], o["sigma_local_uJy"] / o["F_pred_uJy"] / o["calib"]["median_ratio_red"] / np.sqrt(max(o["n_local"], 1)) * 3))
    corr.append(dict(r, ratio=r["ratio"] - off, err=e, local_offset=off))
out["frames_local_corrected"] = corr
out["by_season_local_corrected"] = {}
print("\nafter subtracting each frame's local offset:")
for yr in sorted({r["date"][:4] for r in corr}):
    sel = [r for r in corr if r["date"][:4] == yr and r["filter"] in ("DECam_i", "DECam_z", "DECam_Y")]
    if sel:
        m = wmean(sel); out["by_season_local_corrected"][yr] = m
        print(f'{yr} i/z  n={m["n"]:2d}  present/2003 = {m["mean"]:+.2f} ± {m["err_scaled"]:.2f}  -> 3sig upper {m["mean"] + 3*m["err_scaled"]:.2f}')
m = wmean([r for r in corr if r["filter"] in ("DECam_i", "DECam_z", "DECam_Y")]); out["all_izY_local_corrected"] = m
print(f'ALL i/z n={m["n"]}  present/2003 = {m["mean"]:+.2f} ± {m["err_scaled"]:.2f} (chi2nu {m["chi2nu"]:.1f}) -> 3sig upper {m["mean"] + 3*m["err_scaled"]:.2f}; vs 2003 level: {(m["mean"]-1)/m["err_scaled"]:+.1f} sigma')
json.dump(out, open("decam_results.json", "w"), indent=1)
