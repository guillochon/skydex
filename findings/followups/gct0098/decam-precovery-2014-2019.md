---
parent: gct0098
id: decam-precovery-2014-2019
title: "DECam and Subaru HSC precoveries from 2014 and 2018-19 double GCT0098's arc to 10.1 years; the orbit is scattering"
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "16 new positions on 10 nights in DECaLS and HSC-SSP images (2014-12-30 to 2019-04-05) fit the discovery orbit to 0.16 arcsec or better. The arc grows from 5.0 to 10.1 yr; barycentric a is 273.24 +- 0.03 AU. 51 of 51 orbits scatter in 10 Myr."
repo: https://github.com/gioelecerati/OrbitSift/tree/v0.1.0
evidence:
  - label: New positions
    value: "16 on 10 nights. DECam, DECaLS (NOIRLab prop. 2014B-0404): 7 on 2014-12-30 (r, g), 2018-10-16 (z), 2018-11-04 (r), 2018-12-30 (z), 2019-01-02 (g), 2019-03-06 (r). Subaru HSC, HSC-SSP PDR3 Wide: 9 on 2018-12-12 (i, 2), 2019-03-10 (r), 2019-04-03 (i), 2019-04-05 (r, 5)"
  - label: Fit with the discovery arc
    value: "52 positions, 2014-12-30 to 2025-02-06, rms 0.081 arcsec, chi2/dof 1.00; DECam points 0.04-0.16 arcsec and HSC points 0.02-0.07 arcsec from the fit"
  - label: Prediction test
    value: "DECam points lie 0.12-0.37 arcsec from the 2020-2025 arc's prediction (1.0-2.5 sigma); HSC points lie 0.02-0.06 arcsec from the prediction of the arc plus DECam (0.4-1.0 sigma)"
  - label: Barycentric orbit (epoch 2025-02-06 TDB)
    value: "a 273.24 +- 0.03 AU, e 0.88010, i 14.8024 deg, q 32.7618 +- 0.0001 AU; the 1-sigma error on a shrinks by a factor 2.3"
  - label: Dynamical class
    value: "Scattering: barycentric a of all 51 orbits changes by 24-82 AU within 10 Myr (Gladman et al. 2008 limit 1.5 AU); q stays above 32.3 AU"
  - label: Searched without a detection
    value: "2013-03-10 and four 2016-2018 DECam exposures (position off the CCDs), 2018-10-14 (poor image), SDSS 2006-11-23 (below the limit); 7 Subaru HSC frames of 2019 held only in SMOKA, not retrieved"
reproduce:
  command: "sh findings/followups/gct0098/code/decam-precovery-2014-2019/run_all.sh"
  files:
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/gct0098_precovery_ades_draft.psv
      label: "Draft ADES (PSV) of the 16 new positions, ready for the MPC after review; not submitted"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/new_obs.csv
      label: "The 16 new positions with station, band, S/N, source image and method"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/fit_new.json
      label: "N-body fit to all 52 positions: state, covariance, residuals, elements with errors"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/fit_decam.json
      label: "The same fit to the 36 discovery and 7 DECam positions (the HSC predictions)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/fit_old.json
      label: "The same fit to the 36 discovery positions only"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/compare.json
      label: "Old versus new elements and errors, sky-plane errors at other epochs, offsets of the new points from the old prediction"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decam_meas.json
      label: "Forced measurements on every DECam exposure examined (detections and non-detections)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decam_meas2.json
      label: "Second measurement of two exposures from their original (v1) processing"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/hsc_frames.csv
      label: "The 16 Subaru HSC frames that SSOIS lists, with the HSC-SSP PDR3 file of each measured one"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/hsc_meas.json
      label: "Forced measurements on the 9 HSC CCDs, with the Gaia DR3 check of each CCD's WCS"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_cover.csv
      label: "NOIRLab Source Catalog DR2 exposures that hold the predicted position"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_match.json
      label: "NSC DR2 detections near the prediction on those exposures, with the stationary test"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/nsc_exposures_track_box.csv
      label: "NSC DR2 exposure table of RA 111-135, Dec 0-10 (input of nsc_cover.py)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decam_found.csv
      label: "All public DECam exposures 2012-2020 whose field holds the prediction (NOIRLab archive search)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/targets.csv
      label: "The DECam exposures measured"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/ssois_1999_2020.tsv
      label: "CADC SSOIS answer for 1999-2020 (all archives it indexes)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/static_ls.json
      label: "Legacy Surveys DR10 sources within 2 arcsec of each DECam position (none)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/static_ls_hsc.json
      label: "Legacy Surveys DR10 sources within 2 arcsec of each HSC position (none)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/static_hsc.json
      label: "Forced S/N at each HSC position on the other HSC CCDs that cover it"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decoys.json
      label: "Decoy test on the DECam CCDs: the same measurement at 16 offset positions per CCD"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decoys_hsc.json
      label: "The same decoy test on the HSC CCDs"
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
      label: "DECam CCD retrieval and forced PSF measurement tied to Gaia DR3"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/measure_hsc.py
      label: "The same measurement on HSC-SSP PDR3 CCDs (HSC WCS, mask and timing)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/static_check.py
      label: "Static-source check against the Legacy Surveys DR10 coadd"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/static_hsc.py
      label: "Static-source check on the other HSC CCDs"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decoys.py
      label: "Decoy-position test (DECam)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/decoys_hsc.py
      label: "Decoy-position test (HSC)"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/make_ades.py
      label: "Writes the draft ADES file"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/compare.py
      label: "Old versus new orbit"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/classify_run.py
      label: "10 Myr dynamical classification"
    - path: findings/followups/gct0098/code/decam-precovery-2014-2019/figure.py
      label: "The figure"
  data_inputs: "NOIRLab Astro Data Archive (DECam InstCal CCDs, DECaLS); HSC-SSP PDR3 Wide CORR CCDs (Aihara et al. 2022), not redistributed; NOIRLab Source Catalog DR2, Gaia DR3 and Legacy Surveys DR10 via Data Lab; CADC SSOIS; SDSS DR17; JPL DE440s"
reported_to: "not yet: the draft ADES file is attached for review; nothing was sent to the MPC"
---

## Findings

GCT0098 was found on DECam images from 2020 to 2025 ([original finding](https://skydex.org/gct0098)). We looked for it in older images. The discovery-arc orbit predicts its position in 2014-2019 to within 0.1-0.7 arcsec (99% of orbit clones), at V of about 22.8-23.1. DECam reaches this depth in a single exposure, and Subaru's Hyper Suprime-Cam (HSC) goes deeper.

The object is on **16 images from 10 nights**:

- **7 DECam exposures** from 6 nights, all from the DECam Legacy Survey (DECaLS, NOIRLab prop. 2014B-0404).
- **9 HSC exposures** from 4 nights, all from the HSC Subaru Strategic Program Wide survey, as released in PDR3 ([Aihara et al. 2022](https://doi.org/10.1093/pasj/psab122)).

| UTC mid-exposure | Camera | Band | S/N | RA (deg) | Dec (deg) | O-C RA cos Dec, Dec (arcsec) | Source |
|---|---|---|---|---|---|---|---|
| 2014-12-30 06:57:36 | DECam | r | 14.1 | 120.4091841 | +5.2974095 | -0.033, +0.012 | CCD fit |
| 2014-12-30 07:02:49 | DECam | g | 7.4 | 120.4091380 | +5.2974000 | +0.087, -0.036 | CCD fit |
| 2018-10-16 08:56:19 | DECam | z | 10.1 | 130.4008943 | +3.0878373 | -0.051, -0.013 | CCD fit |
| 2018-11-04 07:08:01 | DECam | r | 10.6 | 130.5641235 | +2.9018402 | +0.089, +0.108 | CCD fit |
| 2018-12-12 12:42:55 | HSC | i2 | 70.7 | 130.3832400 | +2.6750003 | -0.014, +0.013 | CCD fit |
| 2018-12-12 13:01:59 | HSC | i2 | 85.9 | 130.3830625 | +2.6749646 | -0.014, +0.010 | CCD fit |
| 2018-12-30 06:16:17 | DECam | z | 5.7 | 130.0995723 | +2.6574836 | +0.033, +0.143 | CCD fit |
| 2019-01-02 04:04:02 | DECam | g | 7.7 | 130.0442707 | +2.6601951 | +0.048, +0.154 | NSC DR2 |
| 2019-03-06 01:04:08 | DECam | r | 6.5 | 128.7405037 | +3.0232831 | -0.110, +0.119 | CCD fit |
| 2019-03-10 07:42:09 | HSC | r2 | 8.3 | 128.6743883 | +3.0603795 | -0.067, +0.002 | CCD fit |
| 2019-04-03 09:38:52 | HSC | i2 | 17.6 | 128.4315543 | +3.2662601 | -0.000, -0.052 | CCD fit |
| 2019-04-05 05:43:58 | HSC | r2 | 37.1 | 128.4231475 | +3.2809948 | +0.008, +0.018 | CCD fit |
| 2019-04-05 05:45:59 | HSC | r2 | 83.0 | 128.4231458 | +3.2810026 | +0.025, +0.006 | CCD fit |
| 2019-04-05 06:26:07 | HSC | r2 | 82.1 | 128.4230162 | +3.2812199 | +0.021, -0.008 | CCD fit |
| 2019-04-05 06:58:51 | HSC | r2 | 66.3 | 128.4229061 | +3.2814125 | +0.001, +0.035 | CCD fit |
| 2019-04-05 07:29:13 | HSC | r2 | 57.7 | 128.4228128 | +3.2815688 | +0.012, -0.005 | CCD fit |

O-C is the residual from the fit to all 52 positions. "CCD fit" positions are PSF fits on the single CCD, tied to Gaia DR3 stars with proper motions taken to the epoch (astCat Gaia3). The 2019-01-02 position is the NOIRLab Source Catalog DR2 measurement (astCat Gaia2), because the object lies within 25 pixels of the CCD edge there. The S/N in the table is the fit S/N, or 1.0857/magerr for the catalogue point. The HSC exposures are 200 s in i2, and 30 s (2019-03-10 and the first of 2019-04-05) or 150 s in r2. The 30 s exposure of 2019-03-10 has the poorest image (1.1 arcsec FWHM) and the lowest S/N.

**Orbit.** We fitted the 36 discovery positions and the 16 new ones together. The model integrates the Sun and the eight planets from JPL DE440s with REBOUND, with light time and the observatory's topocentric position (W84 for DECam, T09 for Subaru). Fitted to the 36 discovery positions alone, it gives the discovery page's Find_Orb elements: heliocentric a 286.510 AU, e 0.88573, i 14.809 deg, q 32.739 AU, and a largest residual of 0.25 arcsec. The new fit has 52 positions over 10.1 years (2014-12-30 to 2025-02-06), an rms of 0.081 arcsec and chi2/dof 1.00. Every new point lies within 0.16 arcsec of it, and every HSC point within 0.07 arcsec.

| Osculating, epoch 2025-02-06 TDB | 2020-2025 arc (36) | + DECam (43) | + DECam and HSC (52) | Error shrinks by |
|---|---|---|---|---|
| Barycentric a (AU) | 273.164 +- 0.065 | 273.221 +- 0.037 | 273.239 +- 0.029 | 2.3 |
| Barycentric e | 0.880065 +- 0.000029 | 0.880091 +- 0.000016 | 0.880098 +- 0.000012 | 2.3 |
| Barycentric q (AU) | 32.76193 +- 0.00023 | 32.76170 +- 0.00015 | 32.76177 +- 0.00012 | 1.9 |
| Barycentric Q (AU) | 513.57 +- 0.13 | 513.68 +- 0.07 | 513.72 +- 0.06 | 2.3 |
| Heliocentric a (AU) | 286.510 +- 0.072 | 286.574 +- 0.040 | 286.593 +- 0.032 | 2.3 |
| Heliocentric q (AU) | 32.73873 +- 0.00023 | 32.73850 +- 0.00015 | 32.73857 +- 0.00012 | 1.9 |
| i (deg, ecliptic J2000) | 14.80237 | 14.80237 | 14.80237 | 2.0 |

The errors are formal 1-sigma values from the covariance; the last column compares the first and last fits. Scaled by sqrt(chi2/dof), the errors grow by 10% (36 positions), 9% (43) and 0.1% (52). The HSC points move a by 0.5 sigma of the DECam fit and q by 0.4 sigma. They shrink the errors by a further 18-25%, less than the DECam points did, because they fall in the 2018-19 season that DECam already covers. Perihelion was in 2008 April. The 1-sigma sky-plane error of a prediction for 2006-11-23 falls from 1.1 to 0.27 arcsec; for 2035-01-01 it falls from 0.51 to 0.18 arcsec.

**Dynamical class.** We integrated the nominal orbit and 50 clones drawn from the new covariance for 10 Myr. The run uses OrbitSift v0.1.0's REBOUND setup (Sun with the inner planets, Jupiter to Neptune, MERCURIUS) and its classifier, which follows Gladman et al. (2008). All 51 orbits are **scattering**. Their barycentric a changes by 24 to 82 AU (median 49 AU) within 10 Myr; the limit is 1.5 AU. No orbit is ejected, and q never drops below 32.3 AU. The changes in a come from perihelion passages near Neptune's distance. The same run from the discovery-arc fit also gives 51 of 51 scattering, and so does the run from the DECam fit. GCT0098 is a scattering object, not a detached one, despite its large a.

## Checks

- **Predicted before measured.** The positions predicted by the 2020-2025 arc alone sit 0.12-0.37 arcsec from the DECam measurements. Against the combined prediction and measurement errors, that is 1.0-2.5 sigma. We then measured the HSC images at the prediction of the arc plus the DECam points. The HSC positions sit 0.02-0.06 arcsec from it (0.4-1.0 sigma).
- **The HSC WCS.** We used the pipeline's TAN-SIP WCS on each CCD and tied it to Gaia DR3 the same way as for DECam: by the median offset of 14-36 stars of G 17-20.3 within 0.07 deg. The median offsets are 0.02 arcsec or less, and the star-to-star scatter about them is 0.002-0.011 arcsec. Masked pixels are left out, and no HSC fit has an interpolated pixel within 2 pixels.
- **Not stationary.**
  - No Legacy Surveys DR10 source lies within 2 arcsec of any DECam or HSC position.
  - In the NSC DR2 catalogue, none of the five catalogue matches has a counterpart on two other nights.
  - Some HSC CCDs also cover another HSC position at a time when the object was elsewhere. This happens 13 times: the object was 2.4 arcsec away (later on 2019-04-05) or 61-63 arcsec away (2019-04-03 against 2019-04-05). The forced S/N at the position is between -0.9 and 1.0 each time.
  - The 5 positions of 2019-04-05 move 2.4 arcsec in 1.75 hours along the orbit, with residuals of 0.035 arcsec or less.
- **Colour and brightness.** The catalogue magnitudes on 2014-12-30 are r 22.34 +- 0.15 and g 23.15 +- 0.21. This gives g - r = 0.8 +- 0.3, a red colour, which is common among TNOs. In 2018-19 the catalogue gives r 22.72 (2018-11-04), z 22.53 (2018-10-16) and g 23.33 (2019-01-02). The 0.38 mag fade in r from 2014 to 2018 matches the 0.31 mag predicted from the growing distances.
- **Decoys.**
  - DECam: we repeated the measurement at 179 decoy positions, 12 and 24 arcsec from the prediction, on the same CCDs. It found a point source with S/N of at least 5 within 1 arcsec of the decoy 3 times (1.7%). Two of these are one source, seen at the same spot in both 2014 bands; the third is a bright star (S/N 487).
  - HSC: the same test at 140 decoy positions gave 6 hits (4.3%), more than on DECam because HSC reaches fainter field sources. Five are on the 2019-04-05 exposures, whose decoys sample nearly the same sky. The hits lie 0.22-0.89 arcsec from the decoy position, whereas the HSC detections lie 0.02-0.06 arcsec from the prediction.
  - A chance match on each of ten nights, all on one orbit and none with a Legacy Surveys source, is very unlikely.
- **Same tool chain as the discovery.** On two discovery exposures (2020-02-28 and 2020-03-15), our measurements agree with the discovery file to within 0.01 arcsec.

## Searched without a detection

- **DECam 2013-03-10 (two r exposures of 150 s):** the predicted position falls 1077-1307 pixels outside the nearest CCD.
- **DECam 2016-12-21, 2018-02-24, 2018-05-14 and 2018-05-15 (z):** the prediction falls off the CCDs, in gaps or past the edge.
- **DECam 2018-10-14 (z, 250 s):** the prediction is on CCD N5, but the image has 1.6 arcsec seeing and a bright sky. Its forced S/N is -1.0, and the best peak nearby (S/N 3.7) lies 1.9 arcsec away. This is not a detection.
- **DECam 2020-01-06 (g and r, 30 s each):** S/N 4.5 and 4.1, 0.24 and 0.28 arcsec from the prediction. These are below the S/N 5 cut and are not used.
- **Subaru HSC, 7 of the 16 frames SSOIS lists:** 2019-01-07 (g, 90 s), 2019-03-07 (i2, 200 s) and five 2019-03-10 r2 frames. They are not in HSC-SSP PDR3 Wide and are held only in the SMOKA archive, so we did not retrieve them. The other 9 frames are the HSC detections above. The 7 frames would add two nights to the 2018-19 season but would not lengthen the arc.
- **SDSS 2006-11-23 (run 6597):** no catalogue source lies within 6 arcsec of the prediction (1-sigma 1.1 arcsec). The predicted V is 22.8, and single SDSS runs reach r of about 22.2, so this null says little.
- **CADC SSOIS, 1999-2020:** SSOIS lists no CFHT MegaCam or ESO VST image of the path. INT/WFC (2007-2008, 10-30 s), Pan-STARRS1 single exposures (r limit about 21.8) and ZTF are too shallow.
- **Not checked:** photographic plates. At V of about 23 the object is far below their limits.

## Data and reproduction

**DECam.** The DECam images are public InstCal CCDs from the NOIRLab Astro Data Archive, processed by the DECam Community Pipeline. We fetched only the CCD that holds the prediction. The measurement is OrbitSift v0.1.0's forced PSF fit (`orbitsift.images.measure`), the code behind the discovery positions. Because Data Lab's TAP service failed every query on 2026-12-10, we fetched Gaia DR3 stars through the Data Lab Query Manager instead. Mid-exposure times are DATE-OBS + 0.53 s + EXPTIME/2, as in the discovery file.

**HSC.** The HSC images are calibrated single-CCD (CORR) files of HSC-SSP PDR3 Wide ([Aihara et al. 2022](https://doi.org/10.1093/pasj/psab122)), one CCD per exposure. A registered PDR3 user downloaded them; under the HSC-SSP data policy they are not included here. `hsc_frames.csv` gives each file's archive path. `measure_hsc.py` runs the same OrbitSift measurement on them, with these HSC-specific inputs:

- the 0.168 arcsec pixel and the pipeline's TAN-SIP WCS;
- the pipeline's mask, so bad, saturated and no-data pixels are left out;
- the mean of the header start and end times (UTC) as the mid-exposure time, which is the pipeline's DATE-AVG converted from TAI.

**Errors and steps.** Each position's error is its fit error, with a 0.05 arcsec floor. The attached `run_all.sh` lists the steps in order.

**MPC.** We have not reported these positions. `gct0098_precovery_ades_draft.psv` holds them in ADES format for the discoverer or the MPC to review: the DECam positions under W84 and the HSC positions under T09. Archival W84 reports need the archive's SARC approval before submission.

![GCT0098 DECam and HSC precoveries, residuals and 10 Myr dynamics](https://raw.githubusercontent.com/macrogrants/skydex/345149c99c23adc1a523267641be7e9e970f27c3/findings/followups/gct0098/assets/decam-precovery-2014-2019/gct0098_precovery.png)
