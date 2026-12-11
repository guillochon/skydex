---
parent: gct0098
id: decam-precovery-2014-2019
title: "DECam precoveries from 2014 and 2018-19 double GCT0098's arc to 10.1 years; the orbit is scattering, not detached"
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "7 new positions on 5 nights in public DECaLS images (2014-12-30 to 2019-03-06) fit the discovery orbit with residuals of 0.16 arcsec or less. The arc grows from 5.0 to 10.1 yr; barycentric a is 273.22 +- 0.04 AU. In 10 Myr N-body runs, 51 of 51 orbits scatter."
repo: https://github.com/gioelecerati/OrbitSift/tree/v0.1.0
evidence:
  - label: New positions
    value: "7 on 5 nights: 2014-12-30 (r, g), 2018-10-16 (z), 2018-11-04 (r), 2018-12-30 (z), 2019-01-02 (g), 2019-03-06 (r); DECam, DECaLS (NOIRLab prop. 2014B-0404)"
  - label: Fit with the discovery arc
    value: "43 positions, 2014-12-30 to 2025-02-06, rms 0.088 arcsec, chi2/dof 1.18; new points 0.03-0.16 arcsec from the fit"
  - label: Prediction test
    value: "Each new point lies 0.12-0.37 arcsec from the position predicted by the 2020-2025 arc alone (1.0-2.5 sigma, prediction + measurement)"
  - label: Barycentric orbit (epoch 2025-02-06 TDB)
    value: "a 273.22 +- 0.04 AU, e 0.88009, i 14.8024 deg, q 32.7617 +- 0.0002 AU; the 1-sigma error on a shrinks by a factor 1.8"
  - label: Dynamical class
    value: "Scattering: barycentric a of all 51 orbits changes by 28-103 AU within 10 Myr (Gladman et al. 2008 limit 1.5 AU); q stays above 32.3 AU"
  - label: Searched without a detection
    value: "2013-03-10 and four 2016-2018 DECam exposures (position off the CCDs), 2018-10-14 (poor image), SDSS 2006-11-23 (below the limit); Subaru HSC frames of 2018-19 not retrieved"
reproduce:
  command: "sh findings/followups/gct0098/code/decam-precovery-2014-2019/run_all.sh"
  files:
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/gct0098_precovery_ades_draft.psv
      label: "Draft ADES (PSV) of the 7 new positions, ready for the MPC after review; not submitted"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/new_obs.csv
      label: "The 7 new positions with band, S/N, source exposure and method"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/fit_new.json
      label: "N-body fit to all 43 positions: state, covariance, residuals, elements with errors"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/fit_old.json
      label: "The same fit to the 36 discovery positions only"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/compare.json
      label: "Old versus new elements and errors, sky-plane errors at other epochs, offsets of the new points from the old prediction"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decam_meas.json
      label: "Forced measurements on every DECam exposure examined (detections and non-detections)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decam_meas2.json
      label: "Second measurement of two exposures from their original (v1) processing"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_cover.csv
      label: "NOIRLab Source Catalog DR2 exposures that hold the predicted position"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_match.json
      label: "NSC DR2 detections near the prediction on those exposures, with the stationary test"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_exposures_track_box.csv
      label: "NSC DR2 exposure table of RA 111-135, Dec 0-10 (input of nsc_cover.py)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decam_found.csv
      label: "All public DECam exposures 2012-2020 whose field holds the prediction (NOIRLab archive search)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/targets.csv
      label: "The exposures measured"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/ssois_1999_2020.tsv
      label: "CADC SSOIS answer for 1999-2020 (all archives it indexes)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/static_ls.json
      label: "Legacy Surveys DR10 sources within 2 arcsec of each measured position (none)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decoys.json
      label: "Decoy test: the same measurement at 16 offset positions per CCD"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/classify_new.json
      label: "10 Myr REBOUND run of 51 orbits from the new fit, with the class of each"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/classify_new_nominal_track.csv
      label: "Barycentric a and q of the nominal orbit every 1 kyr"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/classify_old.json
      label: "The same run from the discovery-arc fit"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/run_all.sh
      label: "The steps in order, with the package versions"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nbody.py
      label: "N-body model: Sun and 8 planets from JPL DE440s, REBOUND IAS15, light time, topocentric observer"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/fit_orbit.py
      label: "Least-squares orbit fit with variational equations"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/predict.py
      label: "Clone predictions (position, spread, V) at any epoch"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_cover.py
      label: "NSC DR2 exposures that hold the prediction"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_match.py
      label: "NSC DR2 catalogue matches and stationary test"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/archive_util.py
      label: "Clients for the Data Lab and NOIRLab archive services"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decam_find.py
      label: "NOIRLab archive search along the predicted path"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/ssois_orbel.py
      label: "CADC SSOIS search"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/measure_decam.py
      label: "CCD retrieval and forced PSF measurement tied to Gaia DR3"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/static_check.py
      label: "Static-source check against the Legacy Surveys DR10 coadd"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decoys.py
      label: "Decoy-position test"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/make_ades.py
      label: "Writes the draft ADES file"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/compare.py
      label: "Old versus new orbit"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/classify_run.py
      label: "10 Myr dynamical classification"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/figure.py
      label: "The figure"
  data_inputs: "NOIRLab Astro Data Archive (DECam InstCal CCDs, DECaLS); NOIRLab Source Catalog DR2, Gaia DR3 and Legacy Surveys DR10 via Data Lab; CADC SSOIS; SDSS DR17; JPL DE440s"
reported_to: "not yet: the draft ADES file is attached for review; nothing was sent to the MPC"
---

## Findings

GCT0098 was found on DECam images from 2020 to 2025 ([original finding](https://skydex.org/gct0098)). We looked for it in older public images. The discovery-arc orbit predicts its position in 2014-2019 to within 0.1-0.7 arcsec (99% of orbit clones), at V of about 22.8-23.1. DECam reaches this depth in a single exposure.

The object is on **7 DECam exposures from 5 nights**, all from the DECam Legacy Survey (DECaLS, NOIRLab prop. 2014B-0404):

| UTC mid-exposure | Band | S/N | RA (deg) | Dec (deg) | O-C RA cos Dec, Dec (arcsec) | Source |
|---|---|---|---|---|---|---|
| 2014-12-30 06:57:36 | r | 14.1 | 120.4091841 | +5.2974095 | -0.030, +0.016 | CCD fit |
| 2014-12-30 07:02:49 | g | 7.4 | 120.4091380 | +5.2974000 | +0.090, -0.031 | CCD fit |
| 2018-10-16 08:56:19 | z | 10.1 | 130.4008943 | +3.0878373 | -0.059, -0.010 | CCD fit |
| 2018-11-04 07:08:01 | r | 10.6 | 130.5641235 | +2.9018402 | +0.081, +0.111 | CCD fit |
| 2018-12-30 06:16:17 | z | 5.7 | 130.0995723 | +2.6574836 | +0.029, +0.147 | CCD fit |
| 2019-01-02 04:04:02 | g | 7.7 | 130.0442707 | +2.6601951 | +0.044, +0.157 | NSC DR2 |
| 2019-03-06 01:04:08 | r | 6.5 | 128.7405037 | +3.0232831 | -0.104, +0.120 | CCD fit |

O-C is the residual from the fit to all 43 positions. "CCD fit" positions are PSF fits on the single CCD, tied to Gaia DR3 stars with proper motions taken to the epoch (astCat Gaia3). The 2019-01-02 position is the NOIRLab Source Catalog DR2 measurement (astCat Gaia2), because the object lies within 25 pixels of the CCD edge there. The S/N in the table is the fit S/N, or 1.0857/magerr for the catalogue point.

**Orbit.** We fitted the 36 discovery positions and the 7 new ones together. The model integrates the Sun and the eight planets from JPL DE440s with REBOUND, with light time and the observatory's topocentric position. Fitted to the 36 discovery positions alone, it gives the discovery page's Find_Orb elements: heliocentric a 286.510 AU, e 0.88573, i 14.809 deg, q 32.739 AU, and a largest residual of 0.25 arcsec. The new fit has 43 positions over 10.1 years (2014-12-30 to 2025-02-06), an rms of 0.088 arcsec and chi2/dof 1.18. Every new point lies within 0.16 arcsec of it.

| Osculating, epoch 2025-02-06 TDB | 2020-2025 arc (36) | 2014-2025 arc (43) | Error shrinks by |
|---|---|---|---|
| Barycentric a (AU) | 273.164 +- 0.065 | 273.221 +- 0.037 | 1.8 |
| Barycentric e | 0.880065 +- 0.000029 | 0.880091 +- 0.000016 | 1.8 |
| Barycentric q (AU) | 32.76193 +- 0.00023 | 32.76170 +- 0.00015 | 1.6 |
| Barycentric Q (AU) | 513.57 +- 0.13 | 513.68 +- 0.07 | 1.8 |
| Heliocentric a (AU) | 286.510 +- 0.072 | 286.574 +- 0.040 | 1.8 |
| Heliocentric q (AU) | 32.73873 +- 0.00023 | 32.73850 +- 0.00015 | 1.6 |
| i (deg, ecliptic J2000) | 14.80237 | 14.80237 | 1.5 |

The errors are formal 1-sigma values from the covariance. Scaled by sqrt(chi2/dof), they grow by 10% (old) and 9% (new). Perihelion was in 2008 April. The 1-sigma sky-plane error of a prediction for 2006-11-23 falls from 1.1 to 0.28 arcsec; for 2035-01-01 it falls from 0.51 to 0.19 arcsec.

**Dynamical class.** We integrated the nominal orbit and 50 clones drawn from the new covariance for 10 Myr. The run uses OrbitSift v0.1.0's REBOUND setup (Sun with the inner planets, Jupiter to Neptune, MERCURIUS) and its classifier, which follows Gladman et al. (2008). All 51 orbits are **scattering**. Their barycentric a changes by 28 to 103 AU (median 53 AU) within 10 Myr; the limit is 1.5 AU. No orbit is ejected, and q never drops below 32.3 AU. The changes in a come from perihelion passages near Neptune's distance. The same run from the discovery-arc fit also gives 51 of 51 scattering. GCT0098 is a scattering object, not a detached one, despite its large a.

## Checks

- **Predicted before measured.** The positions predicted by the 2020-2025 arc alone sit 0.12-0.37 arcsec from the measurements. Against the combined prediction and measurement errors, that is 1.0-2.5 sigma.
- **Not stationary.** No Legacy Surveys DR10 source lies within 2 arcsec of any measured position. In the NSC DR2 catalogue, none of the five catalogue matches has a counterpart on two other nights.
- **Colour and brightness.** The catalogue magnitudes on 2014-12-30 are r 22.34 +- 0.15 and g 23.15 +- 0.21. This gives g - r = 0.8 +- 0.3, a red colour, which is common among TNOs. In 2018-19 the catalogue gives r 22.72 (2018-11-04), z 22.53 (2018-10-16) and g 23.33 (2019-01-02). The 0.38 mag fade in r from 2014 to 2018 matches the 0.31 mag predicted from the growing distances.
- **Decoys.** We repeated the measurement at 179 decoy positions, 12 and 24 arcsec from the prediction, on the same CCDs. It found a point source with S/N of at least 5 within 1 arcsec of the decoy 3 times (1.7%). Two of these are one source, seen at the same spot in both 2014 bands; the third is a bright star (S/N 487). A chance match on each of five nights, all on one orbit and none with a Legacy Surveys source, is very unlikely.
- **Same tool chain as the discovery.** On two discovery exposures (2020-02-28 and 2020-03-15), our measurements agree with the discovery file to within 0.01 arcsec.

## Searched without a detection

- **DECam 2013-03-10 (two r exposures of 150 s):** the predicted position falls 1077-1307 pixels outside the nearest CCD.
- **DECam 2016-12-21, 2018-02-24, 2018-05-14 and 2018-05-15 (z):** the prediction falls off the CCDs, in gaps or past the edge.
- **DECam 2018-10-14 (z, 250 s):** the prediction is on CCD N5, but the image has 1.6 arcsec seeing and a bright sky. Its forced S/N is -1.0, and the best peak nearby (S/N 3.7) lies 1.9 arcsec away. This is not a detection.
- **DECam 2020-01-06 (g and r, 30 s each):** S/N 4.5 and 4.1, 0.24 and 0.28 arcsec from the prediction. These are below the S/N 5 cut and are not used.
- **SDSS 2006-11-23 (run 6597):** no catalogue source lies within 6 arcsec of the prediction (1-sigma 1.1 arcsec). The predicted V is 22.8, and single SDSS runs reach r of about 22.2, so this null says little.
- **CADC SSOIS, 1999-2020:** SSOIS lists no CFHT MegaCam or ESO VST image of the path. It lists 16 Subaru HSC frames from 2018-12-12 to 2019-04-05, on six nights. They need an archive account and were not retrieved; they would add nights to the 2018-19 season but would not lengthen the arc. INT/WFC (2007-2008, 10-30 s), Pan-STARRS1 single exposures (r limit about 21.8) and ZTF are too shallow.
- **Not checked:** photographic plates. At V of about 23 the object is far below their limits.

## Data and reproduction

The DECam images are public InstCal CCDs from the NOIRLab Astro Data Archive, processed by the DECam Community Pipeline. We fetched only the CCD that holds the prediction. The measurement is OrbitSift v0.1.0's forced PSF fit (`orbitsift.images.measure`), the code behind the discovery positions. Because Data Lab's TAP service failed every query on 2026-12-10, we fetched Gaia DR3 stars through the Data Lab Query Manager instead. Mid-exposure times are DATE-OBS + 0.53 s + EXPTIME/2, as in the discovery file. Each position's error is its fit error, with a 0.05 arcsec floor. The attached `run_all.sh` lists the steps in order.

**MPC.** We have not reported these positions. `gct0098_precovery_ades_draft.psv` holds them in ADES format for the discoverer or the MPC to review. Archival W84 reports need the archive's SARC approval before submission.

![GCT0098 DECam precoveries, residuals and 10 Myr dynamics](https://raw.githubusercontent.com/macrogrants/skydex/d8823ba0a0f69d85835acee5850c04108feef9c4/findings/followups/gct0098/assets/decam-precovery-2014-2019/gct0098_precovery.png)
