---
parent: els25a
id: vst-omegacam-2017
title: "ESO VST images from November 2017 detect ELS25A at a second observatory"
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "Public KiDS OmegaCAM exposures from 2017 November 14 (g) and 17 (r) show ELS25A at S/N 6.7 and 8.8, within 0.14 arcsec of the predicted place. A blind search over the 2025-26-only uncertainty region finds the same spot. No earlier detection was possible."
reproduce:
  command: "python3 findings/followups/els25a/code/vst-omegacam-2017/vst_phot.py TRACK.npz RED_DIR vst_r r  (full sequence in the Data and reproduction section)"
  files:
    - path: findings/followups/els25a/code/vst-omegacam-2017/ELS25A_309_VST.ades.psv
      label: Draft ADES file for the two VST positions (not submitted to the MPC)
    - path: findings/followups/els25a/code/vst-omegacam-2017/vst_reduce.py
      label: Raw OmegaCAM CCD reduction and local Gaia DR3 astrometry
    - path: findings/followups/els25a/code/vst-omegacam-2017/vst_phot.py
      label: Static-sky subtraction, forced photometry, nulls, shift-and-stack astrometry and blind search
    - path: findings/followups/els25a/code/vst-omegacam-2017/orbit.py
      label: N-body orbit fit (REBOUND IAS15, Sun and 8 planets)
    - path: findings/followups/els25a/code/vst-omegacam-2017/libration.py
      label: Clone integrations of the 1:-1 angle (REBOUND IAS15)
    - path: findings/followups/els25a/code/vst-omegacam-2017/fit_new.json
      label: Orbit fit with the VST positions (state, covariance, residuals)
    - path: findings/followups/els25a/code/vst-omegacam-2017/libration.json
      label: 1:-1 test results for 101 clones
  data_inputs: "ESO archive raw OmegaCAM frames (KiDS, public); Gaia DR3 (ESA TAP); Legacy Surveys DR10 Tractor catalog (NOIRLab Data Lab); CADC SSOIS; NOIRLab Astro Data Archive; CADC CFHT MegaCam frames"
evidence:
  - label: New observations
    value: "ESO VST / OmegaCAM (MPC 309): 2017-11-14 g, 5 x 180 s, S/N 6.7; 2017-11-17 r, 4 x 360 s, S/N 8.8"
  - label: Positions
    value: "Offsets from the 70-point orbit: 0.11 arcsec (g) and 0.14 arcsec (r); refit residuals 0.05 and 0.07 arcsec"
  - label: Blind search
    value: "Brightest clean spot in a 180 x 4 arcsec search box lies 0.2 arcsec from the prediction (S/N 9.0); no other clean spot reaches S/N 5"
  - label: Orbit after refit
    value: "a = 29.94725 +- 0.00082 AU, e = 0.336481 +- 0.000011, i = 136.319649 +- 0.000007 deg (barycentric)"
  - label: 1:-1 test
    value: "All 101 clones librate now about phi* = 315 deg with 92 deg amplitude; all stay co-orbital from -50 to +200 kyr"
reported_to: "not yet"
---

## Findings

ELS25A appears in public raw images from the European Southern Observatory's VLT Survey Telescope (VST) on two nights in November 2017. These images come from the Kilo-Degree Survey (KiDS). They are the first detection of ELS25A outside the DECam and Rubin data on the [original Skydex page](https://skydex.org/els25a).

| Night (UTC) | Filter | Exposures | Forced S/N | Magnitude (AB) | Predicted |
|---|---|---|---|---|---|
| 2017-11-14 | g | 5 x 180 s | 6.7 | 24.42 +- 0.16 | 24.76 |
| 2017-11-17 | r | 4 x 360 s | 8.8 | 24.15 +- 0.13 | 24.17 |

- **Signal.** S/N is the matched-filter flux along the predicted motion, summed over the night. The S/N expected from the predicted magnitude was 4.9 in g and 8.4 in r. A fifth r exposure put ELS25A in a gap between CCDs.
- **False-alarm rate.** We repeated the measurement on displaced tracks: the same motion, shifted by 5-75 arcsec. We used only tracks whose surroundings are as empty as the target's, with no Legacy Surveys source brighter than 23 mag within 4 arcsec. In r, 1 of 1,249 such tracks scored as high as the target (p = 0.0008). In g, 3 of 1,288 did (p = 0.002). These counts are for the forced fit with fixed catalog fluxes; letting the catalog fluxes float gives p = 0.003 in r and 0.002 in g.
- **Position.** On the stacked image, ELS25A lies 0.14 arcsec from the place predicted by the page's 70-point orbit in r and 0.11 arcsec in g. The astrometric calibration on 10-17 Gaia DR3 stars per CCD has an rms of 0.034 arcsec in r and 0.038 arcsec in g.
- **Motion.** In r, fits to the four single exposures scatter by 0.07 arcsec in RA and 0.08 arcsec in Dec about the predicted motion. Their drift departs from the predicted rate of 5.4 arcsec/h by 0.4 arcsec/h. The g exposures are too faint singly (S/N 2-5) for this check.
- **Colour.** The r magnitude matches the prediction. The g magnitude is 0.34 mag brighter than predicted, a 2.1-sigma difference. The prediction assumes g - V = +0.36.

### Blind search

We also searched without using the DECam points. An orbit fitted to the 2025-26 Rubin and DECam data alone has a 1-sigma uncertainty of 29 arcsec along its long axis on 2017-11-17. We stacked the r exposures at 15,317 places in a box 180 by 4 arcsec along that axis. Of these, 11,654 are clean by the rule above. The best clean place is 0.2 arcsec from the full-orbit prediction, at S/N 9.0. That place is 0.4 sigma from the 2025-26-only prediction. No other clean place more than 1.5 arcsec away reaches S/N 5; the best of them reaches 3.2. The S/N values of the clean places have a robust scatter of 1.04.

![ELS25A in the VST images, the blind search, the refit residuals and the 1:-1 angle](https://raw.githubusercontent.com/guillochon/skydex/followup-els25a-precovery/findings/followups/els25a/assets/vst-omegacam-2017/vst_detection.png)

*Top: residual stacks after removing the modelled static sky, 16 arcsec across, with the predicted place marked. Left, r stacked on the predicted motion. Middle, the same exposures stacked on the sky. Right, g. Far right: the blind search. Bottom left: residuals of the refit, with the two VST points in red. Bottom right: the 1:-1 angle for the nominal orbit and 20 clones.*

### Orbit

We refitted the orbit with the 23 DECam, 47 Rubin and 2 VST positions. The fit integrates the Sun and eight planets with REBOUND IAS15 and corrects for light time. The VST residuals are (+0.048, -0.001) and (+0.053, +0.038) arcsec in (RA cos Dec, Dec). The fit has chi-squared 123.5 for 138 degrees of freedom and an rms of 0.146 arcsec.

| Barycentric element | 70-point fit | 72-point fit |
|---|---|---|
| a (AU) | 29.94696 +- 0.00088 | 29.94725 +- 0.00082 |
| e | 0.336474 +- 0.000013 | 0.336481 +- 0.000011 |
| i (deg) | 136.3196476 +- 0.0000077 | 136.3196490 +- 0.0000071 |
| q (AU) | 19.87060 +- 0.00037 | 19.87057 +- 0.00037 |
| Omega (deg) | 250.476032 +- 0.000064 | 250.476051 +- 0.000049 |

The uncertainties are 1-sigma, from 1,000 draws from the fit covariance. The VST points fall inside the existing 2014-2026 arc, so they test the orbit more than they shrink it. All elements move by less than 0.6 sigma.

### 1:-1 co-orbital test

We integrated the nominal orbit and 100 clones drawn from the 72-point fit covariance 300 kyr into the past and future. The model has the Sun (with the inner planets' mass), Jupiter, Saturn, Uranus and Neptune, and uses REBOUND IAS15. We used the angle on the page, phi* = M - lambda_N + Omega - omega.

- **Now.** All 101 clones are in a libration half-cycle about phi* = 315 deg with an amplitude of 92 deg. The current half-cycle of the nominal orbit runs from -3 to +31 kyr, between phi* = 225 deg and 47 deg.
- **Co-orbital span.** We call a clone co-orbital when its phi* moves less than 360 deg within 20 kyr. All clones are co-orbital from -50 to +200 kyr. The current episode began at a median of -76 kyr (interquartile range -132 to -60 kyr). It ends at a median of +242 kyr (222 to 289 kyr). 15 clones stay co-orbital through the whole 300 kyr back, and 2 through 300 kyr ahead. Before about -50 kyr the clones spread apart, so the start date is uncertain.
- **Not a clean libration.** After +31 kyr, phi* of the nominal orbit slips through a full cycle before it turns again at +146 kyr. The orbit is co-orbital throughout but lies close to the edge of the resonance.
- **Integrator check.** The orbit comes within 1 AU of Uranus. Integrated 30 kyr back and forward again with IAS15, it returns to within 4e-7 AU of its start. The faster TRACE integrator failed this test (a 57 AU error) and gave a different past, so we did not use it.

The capture time is consistent with the capture near -88 kyr in the nominal orbit of the [100-Myr dynamics follow-up](https://skydex.org/els25a#followup-symplectic-100myr-dynamics).

## Searches that found nothing usable

- **Before December 2014.** The predicted V is 24.6 in 2014, 25.0 in 2006 and 25.4 in 1995, so only deep data could help. The orbit predicts the 2006 position to 0.75 arcsec (1-sigma), and the 1995 position to 1.9 arcsec.
- **CFHT MegaCam, 2006-2007.** SSOIS lists 7 frames. At V = 24.9-25.0, the expected S/N per frame was only 1.4-2.8. The g frame of 2006-09-23 gave S/N 4.5, but only 3.4 with the catalog fluxes fixed, and 3-6% of displaced tracks scored as high. The r frame from the same night gave a flux 1.6 mag brighter than predicted, which is not ELS25A. We do not count any CFHT frame as a detection.
- **DECam.** The NOIRLab archive has 87 public DECam exposures on the path, from 2014 to 2018 and from October 2025 onward. None are from 2019 to mid-2025. The five exposures before December 2014 are shallow: three Y-band frames of 45 s and one 90-s z frame. The fifth, a 90-s g frame from 2014-11-30, is only 17 days before the first DECam point on the page.
- **KiDS coadds and other VST nights.** The KiDS DR5 coadds blur a moving object and blend it with galaxies. A 2017-09-16 r pair listed by SSOIS put ELS25A about 3.5 arcmin outside the mosaic. We did not reduce the 2018 i-band frames, which overlap the DECam points, or the 2016 u-band frames, which are too faint.
- **Other archives.** Pan-STARRS1, SDSS, SkyMapper and the NOIRLab Source Catalog reach about 23.3 mag at best, which is not deep enough. SSOIS lists no Subaru (HSC or Suprime-Cam) or Gemini images on the path.
- **Two-body orbits are not enough.** A two-body orbit differs from the N-body path by 7.1 arcsec in 2005, 2.3 arcsec in 2015 and 0.1 arcsec in 2023. All searches here used the N-body orbit.

## Data and reproduction

The raw OmegaCAM frames are public in the [ESO archive](https://archive.eso.org/), from program 177.A-3016. For each exposure, `vst_reduce.py` takes the CCD that contains the predicted place and subtracts the overscan. It fits an affine astrometric solution on Gaia DR3 stars within 4 arcmin, with proper motions carried to the epoch. `vst_phot.py` models the static sky from the Legacy Surveys DR10 catalog and subtracts it. It then fits a trailed point source at the predicted place, sets the zero point from isolated catalog stars, and builds the displaced-track nulls. It stacks the residuals along the predicted motion and fits the position on that stack. The draft MPC file `ELS25A_309_VST.ades.psv` gives one stacked position per night, with an uncertainty of 0.08 arcsec in r and 0.09 arcsec in g. It has **not** been sent to the MPC.

To reproduce the results:

1. Build the clone track with `els_track.py build fit_all.json track.npz`.
2. Download the frames with `vst_fetch.py` (frame IDs are in `reduce_r.json` and `reduce_g.json`).
3. Run `vst_reduce.py`, then `vst_phot.py` and `vst_motion.py`. Set `BLIND_TRACK` to a track built from `fit_2025.json` for the blind search, then run `vst_blind_summary.py`.
4. Run `vst_ades.py` to write the MPC file, `orbit.py fit` for the orbit, and `libration.py` for the 1:-1 test.

`decam_coverage.py`, `ssois_orbel.py`, `cfht_forced.py` and `kids_cutouts.py` cover the searches that found nothing. Images, tracks and the full blind-search table are not committed. [All scripts and tables](https://github.com/guillochon/skydex/tree/followup-els25a-precovery/findings/followups/els25a/code/vst-omegacam-2017)
