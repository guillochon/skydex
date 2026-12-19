"""Assemble eso_results.json: every ESO dataset near HSC 44261340 taken 2004.4-2013.0 (plus the pre-fade validation epochs),
whether the star's position is on the detector / in the slit / IFU / fibre (and how that was checked), and the photometry."""
import json, pandas as pd, numpy as np
cov = pd.read_csv("header_coverage.csv")
phot = json.load(open("eso_photometry_by_dataset.json"))
P = {(d["instrument"], d["night"], d["filter"]): d for d in phot}
res = dict(target=dict(name="HSC 44261340 (NGC 3621)", ra=169.553735, dec=-32.828286, distance_mpc=6.64, mu=29.11, ebv=0.071,
                       pre_fade_hst2003_ab=dict(F435W=28.998, F555W=25.876, F814W=23.164)),
           method=("Raw frames from the ESO archive; footprints checked from full raw headers (archive.eso.org/hdr) and, for imaging, "
                   "from Gaia-DR3-refined WCS (rms 0.07-0.16\"). Imaging that covers the star was bias-subtracted (pre/overscan), not flat-fielded, "
                   "and measured by fitting a 24\" stamp with the 2003 HST/ACS image (F435W/F555W/F814W interpolated in log-lambda to the "
                   "ground filter, f_nu units) convolved with a fitted elliptical Moffat, plus a tilted plane and a free PSF at the star "
                   "(scene_fit.py). Because the scene contains the star at its 2003 flux, the free PSF measures the change since 2003; "
                   "F_now = F(2003 in scene) + change. The HST scene also sets the flux scale (uJy). Errors are empirical: the robust scatter "
                   "of the same fit at ~250 random positions in the stamp and at ~80 positions 0.8-4\" from the star (larger of the two). "
                   "Constant red field stars (2003 HST V-I>1.5) measured the same way give the calibration factor "
                   "'fieldstar_median_now_over_pred'. Prediction for the star = log-lambda interpolation of its 2003 AB magnitudes."),
           datasets=[], photometry_by_dataset=phot)

def add(**k): res["datasets"].append(k)
# ---- imaging with photometry ----
for d in phot:
    inwin = 2004.4 <= d["decimal_year"] <= 2013.0
    add(dataset=f"{d['instrument']} {d['filter']}", night=d["night"], decimal_year=round(d["decimal_year"], 3), in_window=inwin,
        role="in-window measurement" if inwin else ("pre-window (2004.4-) ESO epoch" if d["decimal_year"] < 2004.4 and d["decimal_year"] > 2004 else "pre-fade validation"),
        covers="yes", how="Gaia-refined WCS of each frame; min distance to usable detector edge %.1f\"" % d["min_edge_arcsec"],
        exptime_s=d["exptime_s"], fwhm_arcsec=round(d["fwhm_arcsec"], 2), F_now_uJy=round(d["F_now_uJy"], 3), sigma_uJy=round(d["sigma_uJy"], 3),
        F_pred_uJy=round(d["F_pred_uJy"], 3), obs_over_pred=round(d["obs_over_pred"], 2), obs_over_pred_err=round(d["obs_over_pred_err"], 2),
        z_vs_present=round(d["z_vs_present"], 1), z_vs_gone=round(d["z_vs_gone"], 1), lim3_ab=round(d["lim3_ab"], 2), lim3_vega=d["lim3_vega"],
        M_lim3_ab=round(d["M_lim3_ab"], 2), verdict=d["verdict"], note=d["note"])
# ---- coverage-only / not measured ----
add(dataset="FORS2 IMAGE,PRE 084.B-0107(A) FIELD-2/FIELD-3 R_SPECIAL+H_Alpha", night="2009-11-25, 2009-12-15", in_window=True, covers="no",
    how="header WCS: target 72-82\" (286-326 px) outside chip edges", verdict="no coverage")
add(dataset="FORS2 ACQUISITION images (383.B-0070 v_HIGH 3 s; 084.B-0107(B) R_SPECIAL 10 s)", night="2009-04-22..2010-03-13", in_window=True,
    covers="partly (at/near the CHIP2 top edge, 0.3-3\" from it, in several)", how="header WCS",
    verdict="not deep enough: 3-34 s exposures; scaling the 150 s R_SPECIAL noise gives 1-sigma ~0.7 uJy in 10 s vs predicted 0.56 uJy")
add(dataset="FORS2 MXU 084.B-0107(B) FIELD1/2/3 (spectroscopy)", night="2010-02-09..2010-03-13", in_window=True, covers="no",
    how="slit RA/Dec/length from INS.MOSi keywords: nearest slitlet is >=23\" (FIELD1), 161\" (FIELD2), 240\" (FIELD3) away", verdict="star not in any slit")
add(dataset="FORS2 MXU through-slit acquisition images", night="2010", in_window=True, covers="no", how="through-mask images only show the slitlets", verdict="no")
add(dataset="NACO Ks 083.B-0279(A)", night="2009-04-10", in_window=True, covers="no",
    how="38 frames: camera S13 (14\" field), pointing 69\" from the target (on the nucleus); jitter/sky offsets never reach it", verdict="no coverage")
add(dataset="SINFONI K 083.B-0279(B)", night="2009-04-04..2010-03-09", in_window=True, covers="no",
    how="IFU 0.8-6.4\" field (0.025/0.1\" scales) pointed 68\" away at the nucleus", verdict="no coverage")
add(dataset="GIRAFFE ARGUS IFU 083.B-0279(C)", night="2009-06-19/20", in_window=True, covers="no",
    how="ARGUS (<=11.5\"x7.3\") pointed 67\" away; OzPoz fibre table read from a raw frame: nearest fibre (sky/fiducial) is 179\" away", verdict="no")
add(dataset="X-shooter 086.B-0651(C) slit spectra + acquisition", night="2010-12-14/17", in_window=True, covers="no",
    how="11\" slit and 1.5' acquisition field centred 69-70\" away (nucleus)", verdict="no")
add(dataset="X-shooter 285.C-5032(A)", night="2010-06-26", in_window=True, covers="no", how="pointing 11.8' away (LUNANORTE)", verdict="no")
add(dataset="UVES 081.D-0793(A) (PN NGC3621-1106)", night="2008-04-29, 2008-06-02", in_window=True, covers="no",
    how="slit (<=12\") and acquisition at 78\" from the target", verdict="no")
add(dataset="APEX LABOCA 870 um 082.B-0679(A), 086.B-0927(A)", night="2008-10-26..28, 2010-08-15/21", in_window=True,
    covers="yes (11.4' array, OTF maps centred 68\" from target)", how="header pointing + array size",
    verdict="not reduced (needs BoA/CRUSH on raw MBFITS); irrelevant depth: a typical LABOCA map rms is a few mJy/19\" beam, while the star's "
            "photosphere + warm dust extrapolates to <<1 uJy at 870 um, and the beam (600 pc) is dominated by disk dust emission")
add(dataset="ISAAC Ks 090.D-0417(A) NGC3621_OFF", night="2012-11-30, 2013-01-01/02", in_window=True, covers="yes (14 of 23 frames on 2012-11-30, header WCS)",
    how="header WCS", verdict="already published (the 2012.9-2013.0 'gone' epoch); not re-measured")
add(dataset="ISAAC 072.D-0129(A)", night="2003-11..2004-02", in_window=False, covers="n/a",
    how="all program dates listed: NGC3621 only on 2004-01-05 and 2004-01-13 (both before 2004.4, 2004-01-13 published)", verdict="no in-window ISAAC epoch")
add(dataset="Phase 3 (ivoa.ObsCore, s_region contains target)", night="-", in_window=False, covers="see note",
    how="43 products: VHS VIRCAM J/Ks tiles+catalogues 2014.15 (post-window; 5-sigma ~20.8/19.9 AB, shallower than the published 2013 ISAAC and 2026 F2 limits), "
        "ALMA 2017-2024 cubes/images (post-window), 2 ELT-GSC catalogues (no date). No Phase 3 product with t_min in 2004.4-2013.0 intersects a 10\" circle; VVV does not cover NGC 3621.",
    verdict="nothing in the window")
json.dump(res, open("eso_results.json", "w"), indent=1)
print(len(res["datasets"]), "dataset rows")
