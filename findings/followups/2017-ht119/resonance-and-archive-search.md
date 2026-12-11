---
parent: 2017-ht119
id: resonance-and-archive-search
title: "2017 HT119: the 5:2 resonance is secure (300/300 clones librate for 10 Myr); no archival image adds a position"
kind: refinement
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "An independent N-body fit of the 22 MPC positions reproduces the published orbit. All 200 1σ and 100 3σ clones librate in the 5:2 resonance for 10 Myr (amplitude 108-117°). A search of public archives back to 1990 found no new detection."
reproduce:
  command: python3 findings/followups/2017-ht119/code/resonance-and-archive-search/fit.py obs.json out/mpc && python3 findings/followups/2017-ht119/code/resonance-and-archive-search/libration.py out/mpc_fit.npz out/lib_s1.npz 200 10 1
  files:
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/orb.py
      label: N-body propagation (REBOUND IAS15, DE440s planets), topocentric observers, light time
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/fit.py
      label: Least-squares orbit fit with covariance and element uncertainties
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/libration.py
      label: 10-Myr WHFast integration of clones and the 5:2 resonant angle
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/lib_summary.py
      label: Libration statistics per run
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/libration_summary.json
      label: Libration results (1σ and 3σ clone sets)
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/mpc_elements.json
      label: Fitted barycentric and heliocentric elements with 1σ errors
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/mpc_resid.csv
      label: Residuals of the 22 MPC positions
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/predicted_positions_1990_2013.csv
      label: Predicted positions, 1σ ellipse and V, 1990-2013
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/noirlab_search.py
      label: NOIRLab Astro Data Archive search along the path (all instruments)
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/decam_fetch.py
      label: DECam CCD retrieval at the prediction
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/decam_measure.py
      label: Gaia DR3 local astrometry, forced and free PSF photometry, decoys, Legacy Surveys template
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/astrom.py
      label: Star detection, Gaia DR3 matching and local polynomial plate solution
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/mosaic_fetch.py
      label: Raw 2009 Mosaic-II amplifier download
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/mosaic_reduce.py
      label: Overscan, trim and sky flat for the raw Mosaic-II frames
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/mosaic_measure.py
      label: Mosaic-II plate solution and forced photometry at the prediction
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/mosaic_depth.py
      label: Mosaic-II zero points and 5σ depths against Gaia G
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/nsc_check.py
      label: NOIRLab Source Catalog DR2 cross-check at each epoch
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/coverage.py
      label: Coverage table builder
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/coverage.csv
      label: Every image measured, with depth, expected and measured S/N and verdict
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/decam_meas.json
      label: Full DECam measurements
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/mosaic2009.json
      label: Full Mosaic-II measurements
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/nsc_check.json
      label: NSC DR2 matches at each epoch
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/ssois_2017ht119.tsv
      label: CADC SSOIS image list, 1990-2026
    - path: findings/followups/2017-ht119/code/resonance-and-archive-search/make_figure.py
      label: Figure
  data_inputs: "MPC observations and orbit of 2017 HT119 (data.minorplanetcenter.net API); CADC SSOIS; NOIRLab Astro Data Archive (DECam instcal, Mosaic-II raw); Gaia DR3; NOIRLab Source Catalog DR2 (Data Lab); Legacy Surveys DR11 coadds; JPL DE440s"
evidence:
  - label: Orbit refit
    value: "22 MPC positions, RMS 0.078\", chi2 13.0 for 38 dof. Barycentric a 55.2572 ± 0.0037 au, e 0.42840 ± 0.00004, i 12.18981 ± 0.00013°, q 31.585 ± 0.004 au (epoch MJD 61200 TDB)"
  - label: 5:2 libration
    value: "200/200 1σ clones and 100/100 3σ clones librate for 10 Myr about 180°; amplitude 110-113° (1σ, 95%), 108-117° (3σ); a stays within 54.6-56.6 au"
  - label: Archive search
    value: "No pre-2013 deep image except four 20-30 s Mosaic-II VR frames (2009 June); 36 further DECam CCDs 2013-2022. No new detection at S/N ≥ 5"
  - label: Prediction uncertainty
    value: "1σ major axis 0.23\" in June 2009 and 1.8\" in 1990, so any deeper archival image can be searched by forced photometry"
---

## Findings

[Original Skydex finding](https://skydex.org/2017-ht119) · The finding classifies 2017 HT119 as "likely" in the 5:2 resonance with Neptune. We refit its orbit, tested the resonance with clones, and searched the public archives for positions before 2013 or in the 2019-2025 gap.

![(a) The 5:2 resonant angle of the nominal orbit and five clones over 10 Myr. (b) Libration amplitude of 200 1σ and 100 3σ clones. (c) Every archival image that covers the predicted position: expected S/N and outcome.](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/2017-ht119/assets/resonance-and-archive-search/resonance_archive.png)

### What the MPC holds
- The MPC has 22 positions, all from the discoverers' submission (MPEC 2026-X26): CFHT MegaCam (T14) 2013 and 2017, DECam (W84) 2014-2019, and Rubin (X05) 2025. The 2017 in the designation comes from the CFHT discovery observation of 2017 April 21. No other observer reported the object before 2026.

### Orbit refit
- We fit a full N-body orbit: Sun, eight planets and Pluto from DE440s, topocentric observers, and light time. It used all 22 positions with their ADES uncertainties, plus 0.05" in quadrature.
- RMS 0.078", chi2 13.0 for 38 degrees of freedom. The largest residual is 0.27" (DECam g, 2019-06-08).
- Barycentric elements at MJD 61200 TDB:
  - a = 55.2572 ± 0.0037 au, e = 0.42840 ± 0.00004, i = 12.18981 ± 0.00013°;
  - q = 31.585 ± 0.004 au, Q = 78.930 ± 0.004 au.
  - These match the finding.
- Heliocentric elements: a = 55.1147 ± 0.0037 au, e = 0.43228 ± 0.00004, q = 31.290 ± 0.004 au. These match the MPC orbit (55.113, 0.43229, 31.288). The finding's barycentric q of 31.6 au and the MPC's heliocentric 31.3 au describe the same orbit.

### The 5:2 resonance is secure
- We drew 200 clones from the fit covariance, and 100 more from the covariance scaled by 3.
- Each clone was integrated for 10 Myr with WHFast and a 120-day step. The model held the Sun, with the inner planets' mass added, and the four giant planets, in the ecliptic J2000 frame.
- The resonant angle is φ = 5λ − 2λ_N − 3ϖ.
  - All 300 clones librate about 180° for the full 10 Myr. None circulates, even briefly.
  - The nominal orbit's amplitude is 111.6°.
  - The 1σ clones span 110.2-113.5° (95% range). The 3σ clones span 107.8-117.4°.
  - The semimajor axis oscillates between 54.6 and 56.6 au. Perihelion never drops below 30.92 au.
- The orbit is already known so well that the whole 3σ cloud sits deep inside the resonance. "Likely 5:2" can be read as "5:2 resonant".

### Archive search (no new positions)
The predicted V is 22.8-22.9 from 1990 to 2013. The 1σ ellipse is 0.23" in June 2009 and 1.8" in 1990, so a deep image needs only forced photometry at the prediction.
- **CADC SSOIS** (by MPC name, 1990-2026): 556 images.
  - Before 2013 it lists only WISE (2010), which is far too shallow.
  - It lists no CFHT, Subaru, ESO or Gemini image before the 2013 CFHT detection.
- **NOIRLab archive before 2013**: 828 records along the 1990-2012 path.
  - Only four deep frames contain the prediction. They are Mosaic-II VR frames on the CTIO 4 m, from SuperMACHO, on 2009 June 25-26: three of 20 s and one of 30 s.
  - We reduced the raw frames (overscan, sky flat from 55 frames) and solved each against Gaia DR3. The local solution has an RMS of 0.02-0.03" on 640-710 stars.
  - The 01:43 UT frame is shallow (5σ G 21.2). A fourth, at 03:21 UT, was clouded out.
  - Calibrated against Gaia G, the two usable frames reach 5σ G = 22.16 and 22.38. The object should be G ≈ 22.7 (assuming G − V = −0.25), so the expected S/N is 3.0 and 3.7.
  - Forced photometry at the prediction gives S/N 1.1 and 3.8. At random positions on the same frames, 11% and 6% of forced fits reach these values.
  - This is not a detection, and these frames cannot give one.
- **DECam, 2013-2022**: 48 public exposures were pointed within 1.1° of the prediction. 39 have a CCD under it. We measured 36 of them; the other 3 fall at a chip edge.
  - **7 are in the MPC arc already.** For a check we re-measured them. The three strongest (2014-05-17, 2015-03-02 and 2017-07-02; forced S/N 7-14) agree with the MPC positions to within 0.2".
  - **13 are too shallow.** These are cloudy, twilit or short exposures, with expected S/N < 3. Among them is the only image in the 2019-2025 gap: DECam i, 2022-09-18. Its 5σ depth is i 21.2, against a predicted i ≈ 22.3.
  - **12 fall on static sources.** This is a crowded field at b ≈ +10°. The NSC DR2 shows a static source (ndet > 2) within 1.5", or the Legacy Surveys DR11 coadd has a source there at S/N > 5.
    - The three z frames of 2017-08-07 give "detections" at S/N 10-15, but they are 0.9 mag too bright. NSC places stars with 9-11 detections within 0.3-0.55".
  - **4 have no detection at S/N ≥ 5.** The best is DECam i on 2018-05-11, at forced S/N 4.1. That falls in an opposition the MPC arc already covers.
- **NOIRLab Source Catalog DR2**: at every DECam epoch above, the only single-detection measurement within 1" of the prediction is the known 2015-03-02 point.
- Pan-STARRS1 stops near declination −30°, and its single-epoch depth (r ≈ 21.8) is 0.6 mag short of the object. DSS, DASCH and the Schmidt plates are 2-4 mag too shallow.

### Notes on the existing arc
- Four of the seven MPC DECam points have low S/N in our forced photometry. These are 2018-05-12 r and g (S/N 3.6 each), 2019-05-01 g (2.0) and 2019-06-08 g (3.3). In each case the S/N matches what the image depth predicts.
- We refit without the two 2019 g points. The orbit barely changes: a = 55.2572 ± 0.0038 au, q = 31.585 ± 0.004 au. The orbit does not depend on them.

### Limits
- No new observations were found, so the uncertainties are unchanged. There is no ADES file to submit.
- The colours used to predict i, z, Y and G are assumed TNO-like values. Only g − r = 1.05 and V − r = 0.37 come from the finding.
- The libration test leaves out the inner planets and Pluto as separate bodies, and it runs for 10 Myr, not the age of the Solar System.
