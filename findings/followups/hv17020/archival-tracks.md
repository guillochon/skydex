---
parent: hv17020
id: archival-tracks
title: "HV17020 holds up: 58 unused images show it at the predicted place at S/N 15.6, but data after 2017 stay thin"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-23
summary: "Stacked along the published orbit with no search, 58 unused CFHT, DECam and Subaru images (2011-2023) give S/N 15.6; the best of 110,878 decoy offsets gives 5.5. Refit: barycentric a = 940.6 +- 1.4 au, q = 53.463 au. After 2017 the signal is only 4.1 sigma."
images:
  figure: findings/followups/hv17020/assets/archival-tracks/track-stacks.png
  figure_caption: "Top: CFHT, DECam and Subaru images not used in the entry, stacked along the orbit fitted to its 17 positions; ticks mark the predicted place, and white patches at the edges of black rings are masked static sources. Bottom: the score of all 58 frames together at the prediction (orange) against the same stack at 110,878 decoy offsets (blue)."
evidence:
  - label: Independent refit of the 17 positions
    value: "Barycentric a 938.84 +- 1.70 au, q 53.4623 +- 0.0014 au, chi2 6.70 for 28 dof: the entry's solution, from separate N-body code"
  - label: Leave one night out
    value: "Every omitted night is predicted within its errors (chi2/dof 0.20-0.27). Without 2006: 0.08-0.22 arcsec; without May 2020: 0.04 and 0.16 arcsec"
  - label: New images at the prediction
    value: "58 of 73 frames usable at the exact place: S/N 15.6; highest of 110,878 correlated decoy offsets (about 3,900 independent) 5.5"
  - label: By camera
    value: "CFHT 2011-13 S/N 7.4 (12 frames); DECam/DES 2013-18 7.0 (28); Subaru HSC 2017-19 11.8 (14); DECam 2023 1.6 (4, inconclusive)"
  - label: After the 2017 season
    value: "S/N 4.1 from 9 frames (2018, 2019, 2023); 1 of 100,996 decoy offsets as high"
  - label: New positions
    value: "5 (2011-08-04, 2012-09-19/20, 2017-06-27, 2017-08-18, 2017-08-27); two of them lie 0.20 and 0.27 arcsec from the prediction, about 3 sigma, unexplained"
  - label: Orbit with the new positions
    value: "Barycentric a 940.6 +- 1.4 au, q 53.4630 +- 0.0011 au, chi2 33.5 for 38 dof; from our own positions alone, a 942.3 +- 1.5 au (chi2 40.7 for 26 dof)"
  - label: Long-term behaviour
    value: "52 orbits, 100 Myr: q stays within 53.41-53.63 au; a wanders by 33-152 au (median 76), 11-40 au in the first 10 Myr"
  - label: Best untested images
    value: "Four 200 s Subaru i2 exposures of 2020-08-14, expected S/N about 8 each, not in HSC-SSP PDR3; not retrieved"
reproduce:
  command: "sh findings/followups/hv17020/code/archival-tracks/run_all.sh"
  files:
    - path: findings/followups/hv17020/code/archival-tracks/hv17020_new_positions_ades_draft.psv
      label: "Draft ADES (PSV) of the 5 new positions, for review; not submitted"
    - path: findings/followups/hv17020/code/archival-tracks/stack_all.json
      label: "Track-stack scores, expected S/N and decoy counts for every group in the table"
    - path: findings/followups/hv17020/code/archival-tracks/newfit.json
      label: "Orbit fits with and without the new positions: states, covariances, residuals"
    - path: findings/followups/hv17020/code/archival-tracks/refit.json
      label: "Independent refit of the 17 published positions and the leave-one-night-out tests"
    - path: findings/followups/hv17020/code/archival-tracks/stage_tests.json
      label: "Seasons predicted from the other seasons: error ellipses and offsets"
    - path: findings/followups/hv17020/code/archival-tracks/astrom.json
      label: "Our position on each published frame and new group"
    - path: findings/followups/hv17020/code/archival-tracks/inject.json
      label: "Planted-source test of the position errors, and the residuals of the nearest Gaia stars"
    - path: findings/followups/hv17020/code/archival-tracks/blank_hsc.json
      label: "Forced photometry on deep Subaru coadds at each position"
    - path: findings/followups/hv17020/code/archival-tracks/clones_summary.json
      label: "100 Myr run of 52 orbits: ranges of a, q and i"
    - path: findings/followups/hv17020/code/archival-tracks/newfit_state.json
      label: "State vector and covariance that start the 100 Myr run"
    - path: findings/followups/hv17020/code/archival-tracks/meas_cfht.json
      label: "Forced measurement, depth and expected S/N of each CFHT exposure"
    - path: findings/followups/hv17020/code/archival-tracks/meas_hsc.json
      label: "The same for Subaru HSC"
    - path: findings/followups/hv17020/code/archival-tracks/meas_decam.json
      label: "The same for DECam"
    - path: findings/followups/hv17020/code/archival-tracks/stack_cfht.json
      label: "Stacks by night, CFHT"
    - path: findings/followups/hv17020/code/archival-tracks/stack_hsc.json
      label: "Stacks by night, HSC"
    - path: findings/followups/hv17020/code/archival-tracks/stack_decam.json
      label: "Stacks by season and band, DECam"
    - path: findings/followups/hv17020/code/archival-tracks/groups_all.json
      label: "Which frames enter each stack"
    - path: findings/followups/hv17020/code/archival-tracks/groups_cfht.json
      label: "The same by night, CFHT"
    - path: findings/followups/hv17020/code/archival-tracks/groups_hsc.json
      label: "The same by night, HSC"
    - path: findings/followups/hv17020/code/archival-tracks/groups_decam.json
      label: "The same by season and band, DECam"
    - path: findings/followups/hv17020/code/archival-tracks/groups_astrom.json
      label: "Which frames enter each position"
    - path: findings/followups/hv17020/code/archival-tracks/track.csv
      label: "Predicted track 2000-2026 with error ellipse and r magnitude"
    - path: findings/followups/hv17020/code/archival-tracks/ssois.tsv
      label: "CADC SSOIS answer, 1997-2025"
    - path: findings/followups/hv17020/code/archival-tracks/noirlab.csv
      label: "DECam exposures near the track (NOIRLab archive)"
    - path: findings/followups/hv17020/code/archival-tracks/cadc_direct.csv
      label: "CADC images since March 2020 centred within 1.2 degrees"
    - path: findings/followups/hv17020/code/archival-tracks/cfht_ccds.csv
      label: "CFHT CCDs holding the prediction"
    - path: findings/followups/hv17020/code/archival-tracks/hsc_ccds.csv
      label: "HSC-SSP visits, with the PDR3 file or the reason there is none"
    - path: findings/followups/hv17020/code/archival-tracks/decam_ccds.csv
      label: "DECam CCDs holding the prediction, or off CCD"
    - path: findings/followups/hv17020/code/archival-tracks/run_all.sh
      label: "The steps in order"
    - path: findings/followups/hv17020/code/archival-tracks/nbody.py
      label: "N-body model"
    - path: findings/followups/hv17020/code/archival-tracks/orbit.py
      label: "Orbit fit and leave-one-out tests"
    - path: findings/followups/hv17020/code/archival-tracks/stage_tests.py
      label: "Season tests"
    - path: findings/followups/hv17020/code/archival-tracks/track.py
      label: "Ephemeris and magnitudes"
    - path: findings/followups/hv17020/code/archival-tracks/ssois_search.py
      label: "SSOIS search"
    - path: findings/followups/hv17020/code/archival-tracks/noirlab_search.py
      label: "NOIRLab search"
    - path: findings/followups/hv17020/code/archival-tracks/cadc_direct.py
      label: "Direct CADC search"
    - path: findings/followups/hv17020/code/archival-tracks/trim.py
      label: "Cuts the archive listings to relevant rows"
    - path: findings/followups/hv17020/code/archival-tracks/cfht_fetch.py
      label: "CFHT cutouts"
    - path: findings/followups/hv17020/code/archival-tracks/decam_find.py
      label: "DECam CCD lookup"
    - path: findings/followups/hv17020/code/archival-tracks/decam_fetch.py
      label: "DECam download"
    - path: findings/followups/hv17020/code/archival-tracks/hsc_archive.py
      label: "HSC-SSP PDR3 client (credentials from the environment)"
    - path: findings/followups/hv17020/code/archival-tracks/hsc_find.py
      label: "HSC CCD lookup"
    - path: findings/followups/hv17020/code/archival-tracks/hsc_fetch.py
      label: "HSC download"
    - path: findings/followups/hv17020/code/archival-tracks/measure.py
      label: "Gaia tie, PSF, zero point and matched filter"
    - path: findings/followups/hv17020/code/archival-tracks/maps.py
      label: "Flux maps along the track"
    - path: findings/followups/hv17020/code/archival-tracks/static.py
      label: "Static-source mask from Legacy Surveys DR10"
    - path: findings/followups/hv17020/code/archival-tracks/stack.py
      label: "Track stacks and decoys"
    - path: findings/followups/hv17020/code/archival-tracks/astrometry.py
      label: "Positions"
    - path: findings/followups/hv17020/code/archival-tracks/inject.py
      label: "Planted-source test"
    - path: findings/followups/hv17020/code/archival-tracks/blank_hsc.py
      label: "Empty-spot check"
    - path: findings/followups/hv17020/code/archival-tracks/newfit.py
      label: "New orbit fits"
    - path: findings/followups/hv17020/code/archival-tracks/clones.py
      label: "100 Myr integration"
    - path: findings/followups/hv17020/code/archival-tracks/clones_summary.py
      label: "Its summary"
    - path: findings/followups/hv17020/code/archival-tracks/make_ades.py
      label: "Draft ADES writer"
    - path: findings/followups/hv17020/code/archival-tracks/figure.py
      label: "The figure"
  data_inputs: "CFHT MegaCam processed CCDs (CADC); DECam InstCal CCDs (NOIRLab Astro Data Archive; DES and ODIN programs); HSC-SSP PDR3 Wide CORR CCDs and coadd cutouts, not redistributed; Legacy Surveys DR10; Gaia DR3 and Pan-STARRS1 through the ESA Gaia archive; CADC SSOIS; JPL DE440s; the entry's positions.csv"
reported_to: "not yet: a draft ADES file is attached for review; nothing was sent to the MPC"
---

## Findings

The [entry](https://skydex.org/hv17020) rests on 17 positions, with two thin links: a seven-minute pair in 2011 and two faint stacks in May 2020. We refitted the orbit, predicted where HV17020 should be in every archive image we could find, and measured the images the entry did not use. **The object is there.** Data after 2017 support it only weakly.

**The refit agrees.** Our own code (REBOUND, JPL DE440s, light time, topocentric observers) returns the published solution: barycentric a = 938.84 ± 1.70 au, q = 53.4623 ± 0.0014 au. We then left out one night at a time and predicted it from the others:

| Night left out | Positions | Offset from prediction (arcsec) | Prediction 1σ ellipse (arcsec) | χ² / dof | a (au) |
|---|---|---|---|---|---|
| 2006-08-22 | 3 | 0.22, 0.17, 0.08 | 0.38 × 0.15 | 1.2 / 6 | 938.6 ± 1.8 |
| 2011-08-31 | 2 | 0.03, 0.12 | 0.10 × 0.03 | 0.9 / 4 | 938.9 ± 1.7 |
| 2017-07-30 | 5 | 0.05–0.13 | 0.11 × 0.03 | 2.7 / 10 | 936.6 ± 3.9 |
| 2017-09-17 | 3 | 0.05–0.10 | 0.08 × 0.03 | 1.6 / 6 | 937.3 ± 3.1 |
| 2017-09-24 | 2 | 0.12, 0.01 | 0.04 × 0.03 | 1.1 / 4 | 939.3 ± 1.8 |
| 2020-05-25 (stacks) | 2 | 0.04, 0.16 | 0.11 × 0.03 | 0.9 / 4 | 939.1 ± 1.8 |

A harder test drops two seasons. Fitted to 2011 and 2017 only, the orbit confines 2006 to a strip 20″ × 0.15″ (1σ). The 2006 positions lie about 0.04″ from its centre line and 0.9σ along it. The 3σ region covers only 0.03 square arcminutes, which leaves little room for a chance match.

**New images at the predicted place.** The published orbit fixes the position to better than 0.4″ (1σ) at any date from 2000 to 2026. For each usable archive image we made a point-source flux map tied to Gaia DR3, then added the maps in the moving frame of the prediction. The score is read at exactly zero offset. Nothing is searched, in position or in rate. Decoys are the same sum at every offset between 5″ and 38″.

| Unused images | Frames used / available | S/N at prediction | Expected S/N | Decoy offsets as high |
|---|---|---|---|---|
| CFHT, 2011-08-04, 2012-09, 2013-08-30 | 12 / 12 | 7.4 | 9.2 | 5 of 88,907 |
| DECam (DES), 2013–2018 | 28 / 37 | 7.0 | 10.4 | 0 of 111,408 |
| Subaru HSC, 2017–2019 | 14 / 18 | 11.8 | 24.3 | 0 of 109,229 |
| DECam narrowband (ODIN), 2023 | 4 / 6 | 1.6 | 2.6 | 4,517 of 107,742 |
| All before 2017 | 29 / 34 | 9.6 | 12.1 | 0 of 107,340 |
| All after the 2017 season | 9 / 11 | 4.1 | 7.1 | 1 of 100,996 |
| **All** | **58 / 73** | **15.6** | **28.0** | **0 of 110,878** |

Neighbouring decoy offsets are correlated: the field holds about 3,900 independent ones. The frames not used have a static source at the predicted place. "Expected" uses one mean magnitude per band. It is clearly too optimistic for HSC, where the magnitudes we assumed for the z and Y bands were guesses, and this affects only the weighting.

The pre-2017 result matters most. It comes from CFHT and DECam images of 2011–2016, years in which the entry has only the 2011 pair, and the entry used no DECam data at all. It also supplies what that pair lacked: 2011-08-04 alone gives S/N 5.4, 27 days earlier and 0.3° away.

**New positions.** Five groups reach S/N 4.5 with no neighbour in the way:

| Mid-time (UTC) | Images | S/N | Band, mag | RA (deg) | Dec (deg) | From prediction E, N (arcsec) | Error (arcsec) |
|---|---|---|---|---|---|---|---|
| 2011-08-04 12:47:44 | CFHT, 2 | 5.6 | r 25.09 ± 0.19 | 354.4986385 | −0.7477088 | +0.10, −0.06 | 0.07 |
| 2012-09-19 16:53:19 | CFHT, 7 over two nights | 5.1 | g, r, i | 355.1082022 | −0.7431299 | +0.16, −0.04 | 0.09 |
| 2017-06-27 14:33:03 | HSC, 1 | 8.5 | i 24.81 ± 0.13 | 1.3742413 | +0.8651988 | −0.20, +0.04 | 0.05 |
| 2017-08-18 09:29:27 | HSC, 3 | 4.7 | g 25.84 ± 0.23 | 1.1421347 | +0.7361512 | +0.14, 0.00 | 0.11 |
| 2017-08-27 14:40:47 | HSC, 1 | 5.9 | g 25.30 ± 0.18 | 1.0444112 | +0.6884691 | −0.18, −0.20 | 0.08 |

**The orbit with them.**

| Fit | Positions | a (au) | q (au) | χ² / dof |
|---|---|---|---|---|
| Entry's positions | 17 | 938.8 ± 1.7 | 53.4623 ± 0.0014 | 6.7 / 28 |
| Entry's + new | 22 | 940.6 ± 1.4 | 53.4630 ± 0.0011 | 33.5 / 38 |
| Same, without the May 2020 stacks | 20 | 941.0 ± 1.4 | 53.4627 ± 0.0011 | 29.9 / 34 |
| Only positions we measured, none of the entry's | 16 | 942.3 ± 1.5 | 53.4637 ± 0.0011 | 40.7 / 26 |

The last row re-measures 11 of the entry's exposures and adds the five new groups, so it shares some pixels with the entry but no centroids. It has no 2020 data. All rows agree that a is near 940 au and q near 53.46 au. The spread between them, about 3 au, is a fairer uncertainty on a than any one formal error.

**Long-term behaviour.** The entry has no long integration, so we ran the nominal orbit and 51 clones from the new fit for 100 Myr with the four giant planets (REBOUND, MERCURIUS). None is ejected. Perihelion stays between 53.41 and 53.63 au, far outside Neptune's reach, and the inclination stays between 10.5° and 11.0°. The semimajor axis is not fixed: it wanders between 800 and 1,077 au, by a median of 76 au over the run and by 11 to 40 au within the first 10 Myr. So the perihelion is detached, but every clone exceeds the 1.5 au in 10 Myr that Gladman et al. (2008, in *The Solar System Beyond Neptune*, p. 43) use to separate scattering from detached orbits. By that rule HV17020 would be a (weakly) scattering object, an expected effect of distant planetary kicks on so loosely bound an orbit. The run leaves out passing stars, the Galactic tide and any unseen planet. A repeat of five orbits for 10 Myr with half the time step gives the same size of wander (15 to 40 au, against 25 to 39 au).

## Checks

- **Two positions disagree by more than their errors.** On 2017-06-27 and 2017-08-27 the source sits 0.20″ and 0.27″ from the prediction, against combined errors near 0.06″ and 0.08″ (about 3σ each). We planted 300 sources of the same brightness in each frame; at most one landed as far from its true place. The nearest Gaia stars show no local distortion, the mask flags no cosmic ray, and deep Subaru coadds show nothing at either spot. We have no explanation. Leaving both out of our own-position fit gives a = 940.7 ± 1.8 au with χ² 22.5 for 22 dof.
- **Error bars.** On 11 of the entry's exposures our positions scatter by 0.078″ per axis about the published orbit, slightly more than photon noise. We added 0.035″ in quadrature to every position to cover it. The entry's residuals on its 15 single exposures are smaller (0.040″), and it says selection may contribute to its low χ². Our χ² is closer to what noise should give.
- **Empty at other dates.** Forced photometry on HSC-SSP r and i coadds at all five new places gives no source: S/N lies between −1.6 and 2.1 everywhere, with 1σ sky noise at magnitude 27.0–28.1.
- **A neighbour to avoid.** Early on 2017-07-30 the object passed about 0.8″ from a static source. Our simple fit is pulled onto it in visits 124556, 124594 and 124604, so we left all three out of our fits, and 124556 out of the stacks. The entry used the last two; its positions there fit the orbit well. Two more entry frames (124664 and 130074) gave no usable measurement in our code.
- **The method recovers known detections.** The entry's own frames score 9.8 (2006), 6.7 (2011) and 14.7 (HSC 2017) with the same code.

## Searched without a result

- **DECam 2023 (ODIN, N540 and N708).** S/N 1.6 where 2.6 was expected: not deep enough to confirm or refute.
- **DECam 2024-10-10 (r, 52 × 150 s).** This would have been the deepest test after 2020, but the prediction falls about 18′ outside the nearest CCD.
- **DECam 2020-11-11 and 12 (g, 6 × 600 s).** The prediction falls off the CCDs. Of 85 DECam exposures checked, 38 miss it this way.
- **Other DECam, 2024–2025.** Exposures of 35–40 s and one shallow narrowband night are far above the object's brightness (r about 25.1).
- **CFHT.** 2011-10-24 falls just off the usable CCD area. 2012-08-18 has trailed stars and reaches only r of about 22.5. No CFHT broadband image after 2020 covers the prediction. We did not measure the u-band images of 2009 and 2018.
- **Subaru, 2020-08-14 (i2, 4 × 200 s).** Expected S/N is about 8 in each frame. These are the best images we know of for settling the 2020s. They are not in HSC-SSP PDR3, and we did not reach the SMOKA archive that holds the raw data. Sixteen HSC-SSP frames from 2017 are also absent from PDR3.
- **Subaru, May 2020.** We could not open the archive that serves these processed frames. The entry's two May stacks are therefore **not independently re-measured here**, and neither are the other nights of that run.
- **Pan-STARRS, ZTF, SkyMapper, VISTA and others listed by SSOIS.** Single exposures are too shallow for r of about 25. Rubin data were not checked.

## Limits

- There is still no clear detection after 2017. Our 4.1σ is a sum of nine frames from 2018, 2019 and 2023, and no single night in it is a detection. The entry's May 2020 stacks are 3.2σ and 4.6σ. New images are still needed.
- The new images were found with the entry's orbit. They test that orbit; they are not a blind discovery.
- The entry's README mentions weak 2012, 2013, 2016 and 2019 leads that it left out. Some of the images here are probably the same ones.
- Magnitudes in Y and in the narrow bands use the nearest Pan-STARRS band and are good to about 0.2 mag.
- AI assistance: an AI agent (Claude) wrote the code, ran the measurements and drafted this text for the author.

## Data and reproduction

Subaru images are HSC-SSP PDR3 Wide single-CCD files ([Aihara et al. 2022](https://doi.org/10.1093/pasj/psab122)), downloaded by a registered user and not included here. The attached `run_all.sh` lists every step in order. `stack_all.json` holds the scores above, `newfit.json` the orbit fits and `inject.json` the planted-source test. The draft ADES file has the five new positions and has not been sent to the Minor Planet Center.
