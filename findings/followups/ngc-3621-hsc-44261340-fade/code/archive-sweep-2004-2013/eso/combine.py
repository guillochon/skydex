"""Combine per-frame scene-fit results into per-dataset measurements and write eso_results.json.
Per dataset (instrument, night, filter, pointing-independent): inverse-variance mean of the present-epoch flux F_now
(empirical per-frame sigma), obs/pred vs the 2003-HST-interpolated prediction, significance vs 'still present' and
vs 'gone', the 3-sigma upper limit, and the field-star calibration factor (median now/pred of constant red stars)."""
import json, numpy as np, collections, pandas as pd
MU, EBV = 29.11, 0.071
def a_lam(lam):  # A_lambda / E(B-V), approx. Fitzpatrick (1999) R_V=3.1
    return float(np.interp(lam, [0.36, 0.44, 0.55, 0.65, 0.80, 1.25], [4.8, 4.1, 3.1, 2.5, 1.8, 0.9])) * EBV
VEGA = {"R_SPECIAL": 0.21, "BB#Rc/162_ESO844": 0.21, "Rc/162": 0.21, "v_HIGH": 0.02, "BB#V/89_ESO843": 0.02, "V_BESS": 0.02, "V/89": 0.02,
        "I_BESS": 0.45, "b_HIGH": -0.09, "BB#B/123_ESO878": -0.09, "B_BESS": -0.09, "B/99": -0.09}
NEBULAR = {"H_Alpha", "NB#Halpha/7_ESO856", "Halpha/7", "NB#665/12_ESO858", "665/12", "NB#OIII/8_ESO859", "HeI", "HeII", "FILT_485_37"}
rows = []
for fn, inst in (("scene_fit_results.jsonl", "FORS2"), ("scene_fit_wfi.jsonl", "WFI"), ("scene_fit_wfi2000.jsonl", "WFI"), ("scene_fit_prefade.jsonl", None)):
    try:
        for l in open(fn):
            o = json.loads(l); o["instrument"] = inst or ("FORS1" if o["file"].startswith("FORS.") else "FORS2"); rows.append(o)
    except FileNotFoundError: pass
groups = collections.OrderedDict()
for o in sorted(rows, key=lambda o: o["date"]):
    groups.setdefault((o["instrument"], o["date"][:10], o["filter"]), []).append(o)
PUBLISHED = {("FORS2", "2009-04-25", "FILT_691_55"): "published (re-measured here as a cross-check)",
             ("FORS2", "2010-03-11", "H_Alpha"): "published as an H-alpha emission null (re-measured here for continuum)"}
out = []
for (inst, night, filt), L in groups.items():
    # bias-correct with the median PSF amplitude fitted at local control positions 0.8-4" from the star (the scene model
    # over-predicts compact flux in this crowded region, so a free PSF fits slightly negative everywhere there)
    F_raw = np.array([o["F_now_uJy"] for o in L]); bias = np.array([o.get("local_ctrl_median_uJy", 0.0) for o in L])
    F = F_raw - bias; s = np.array([o["sigma_emp_uJy"] for o in L])
    w = 1/s**2; Fm = float(np.sum(w*F)/np.sum(w)); sm = float(np.sqrt(1/np.sum(w)))
    chi2 = float(np.sum(w*(F - Fm)**2)); dof = len(L) - 1
    if dof > 0 and chi2/dof > 1: sm *= np.sqrt(chi2/dof)  # inflate for excess frame-to-frame scatter
    Fp = L[0]["F_pred_uJy"]; lam = L[0]["lam_um"]
    cal = [o["calib"]["median_ratio_red"] for o in L if o.get("calib")]
    calm = float(np.median(cal)) if cal else np.nan
    lim3 = 23.9 - 2.5*np.log10(max(Fm, 0) + 3*sm)
    A = a_lam(lam)
    d = dict(instrument=inst, night=night, filter=filt, lam_um=lam, n_frames=len(L), exptime_s=float(sum(o["exptime"] for o in L)),
             mjd=float(np.mean([o["mjd"] for o in L])), decimal_year=float(2000 + (np.mean([o["mjd"] for o in L]) - 51544.5)/365.25),
             fwhm_arcsec=float(np.median([o["fwhm_arcsec"] for o in L])), min_edge_arcsec=float(min(o["edge_arcsec_y"] for o in L)),
             F_now_uJy=Fm, sigma_uJy=sm, F_now_uncorrected_uJy=float(np.sum(w*F_raw)/np.sum(w)), local_bias_uJy=float(np.sum(w*bias)/np.sum(w)), F_pred_uJy=Fp, pred_ab=L[0]["pred_ab"], obs_over_pred=Fm/Fp, obs_over_pred_err=sm/Fp,
             z_vs_present=(Fm - Fp)/sm, z_vs_gone=Fm/sm, frame_chi2_dof=(chi2/dof if dof > 0 else None),
             fieldstar_median_now_over_pred=calm, obs_over_pred_calibrated=(Fm/Fp)/calm if cal and calm > 0.3 else None,
             lim3_ab=float(lim3), lim3_vega=(float(lim3 - VEGA[filt]) if filt in VEGA else None), A_lambda=A,
             M_lim3_ab=float(lim3 - MU - A), pred_M_ab=float(L[0]["pred_ab"] - MU - A),
             depth_ok=bool(3*sm < Fp), note=PUBLISHED.get((inst, night, filt), ""), frames=[o["file"] for o in L])
    # conservative error: frames of one dataset share the same HST scene template, so the local (target-region) model
    # mismatch need not average down; use the larger of the combined error and the median per-frame local-control scatter
    s_cons = float(max(sm, np.median([o.get("sigma_local_uJy", np.nan) for o in L])))
    d.update(sigma_conservative_uJy=s_cons, z_vs_present_conservative=(Fm - Fp)/s_cons, z_vs_gone_conservative=Fm/s_cons)
    nebular = filt in NEBULAR
    d["nebular_line_filter"] = nebular
    if nebular: v = "systematics-limited (nebular line in filter; HST continuum scene lacks it)" + ("; not deep enough anyway" if not d["depth_ok"] else "")
    elif d["z_vs_gone"] > 3 and d["z_vs_present"] > -2: v = "still there"
    elif d["z_vs_present_conservative"] < -3 and d["z_vs_gone"] < 2: v = "gone (>=2x fainter than 2003), robust"
    elif d["z_vs_present"] < -2.5 and d["z_vs_gone"] < 2: v = "probably gone/faded (2.5-3 sigma)"
    elif not d["depth_ok"]: v = "not deep enough"
    else: v = "inconclusive"
    d["verdict"] = v
    out.append(d)
json.dump(out, open("eso_photometry_by_dataset.json", "w"), indent=1)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
df = pd.DataFrame(out)
print(df[["instrument", "night", "filter", "n_frames", "exptime_s", "fwhm_arcsec", "min_edge_arcsec", "local_bias_uJy", "F_now_uJy", "sigma_uJy", "F_pred_uJy", "obs_over_pred", "obs_over_pred_err",
          "z_vs_present", "z_vs_present_conservative", "z_vs_gone", "fieldstar_median_now_over_pred", "lim3_ab", "verdict"]].round(2).to_string())
