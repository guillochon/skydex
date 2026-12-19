---
parent: ngc-3621-hsc-44261340-fade
id: decam-2014-2025-and-early-hubble
title: "DECam shows HSC 44261340 stayed gone in 2014–2025; Hubble has no image of the star before April 2001"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-19"
summary: "Forced photometry on 18 public DECam i/z frames from 2014–2025 puts the star below 9% of its 2003 flux (3σ), with no recovery in any season. The 2001 Hubble UV frames that list this position are Earth-flat calibrations, and older Hubble images miss the star."
evidence:
  - label: "DECam, 2014–2025"
    value: "18 i/z frames in six seasons: flux at the star is −0.16 ± 0.08 of its 2003 Hubble flux, a 3σ upper limit of 0.09. The star is at least 2.6 mag fainter than in 2003, about 14σ below the 2003 level."
  - label: "No recovery"
    value: "Every season's mean is consistent with zero. The deepest season, 2025 (7 frames), gives −0.14 ± 0.11 (3σ upper limit 0.20)."
  - label: "Hubble before 2001-04-27"
    value: "No frame contains the star. The nearest is a 1994-08-17 WFPC2 F606W snapshot, where the star falls 52 pixels (about 5″) off the WF2 chip."
  - label: "2001-04-27 UV frames"
    value: "F218W, F255W, F300W and F336W frames from program 8816 are Earth-flat calibrations (TARGNAME EARTH-CALIB, IMAGETYP ECAL, PHOTFLAM 0) with no stars in them. They say nothing about the star."
images:
  figure: findings/followups/ngc-3621-hsc-44261340-fade/assets/decam-2014-2025-and-early-hubble/decam.webp
  figure_caption: "Top: DECam flux at the star relative to its 2003 Hubble brightness (1 = unchanged, 0 = gone), per frame (i red, z blue) and per season (open diamonds), after the local-offset correction. The grey band is the mean of all 18 frames. Bottom: two DECam z frames, the 2003 Hubble scene model with the star at its 2003 brightness, and the difference."
reproduce:
  command: "cd findings/followups/ngc-3621-hsc-44261340-fade/code/decam-2014-2025-and-early-hubble/decam && python3 combine.py"
  data_inputs: "DECam single-CCD instcal images, data-quality masks and weight maps from the NOIRLab Astro Data Archive (about 0.5 GB, downloaded by get_ccds.py, not committed). The 2003 Hubble ACS images, Hubble catalogue and Gaia list come from the archive-sweep ESO folder. The Hubble checks use the ESA eHST archive and two WFPC2 c0m files from MAST. combine.py rebuilds decam_results.json from the committed scene_fit_results.jsonl; the figure also needs the stamps that scene_fit.py writes."
  files:
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/decam-2014-2025-and-early-hubble/README.md
      label: "Run order and method"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/decam-2014-2025-and-early-hubble/decam/scene_fit.py
      label: "Scene-model photometry (2003 Hubble image as the model)"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/decam-2014-2025-and-early-hubble/decam/combine.py
      label: "Frame cuts, local-offset correction and season means"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/decam-2014-2025-and-early-hubble/decam/decam_results.json
      label: "Per-frame and per-season DECam results"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/decam-2014-2025-and-early-hubble/hubble_pre2001/coverage.txt
      label: "Which early Hubble footprints contain the star, and how far the others miss"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/decam-2014-2025-and-early-hubble/hubble_pre2001/check_frames.txt
      label: "1994 chip offsets and 2001 UV header checks"
---

## Why these two checks

Géron et al. (2026, arXiv:2609.31844) studied SN 2024ggi, which lies 2′ from HSC 44261340, using ATLAS, DECam, Spitzer IRAC and archival WFPC2 images. Earlier follow-ups measured the star in Spitzer IRAC, and the 1995 WFPC2 images do not cover it. DECam had not been measured at the star's position. We also checked every Hubble image taken before 2001-04-27, to see whether any earlier Hubble image exists.

## DECam, 2014–2025

The NOIRLab archive holds 156 public DECam exposures near the star, from 2014 to 2025. In 68 of them the star lands on a CCD. Eight are from 2026 and stay proprietary until September 2027. We prepared 38 frames, one processing version per exposure, and fitted each the same way as the ESO frames in the [archive sweep](https://skydex.org/ngc-3621-hsc-44261340-fade#followup-archive-sweep-2004-2013). The model is the 2003 Hubble ACS image, interpolated to the DECam filter and smoothed with a fitted Moffat PSF, plus a tilted plane and a free point source at the star. The model holds the star at its 2003 brightness, so the free term measures the change since 2003. Field stars from the 2003 Hubble catalogue calibrate each frame. Errors come from the same fit repeated at random positions in the stamp.

We kept 18 i and z frames. The excluded frames are:

- all g frames: the star was about 0.04 μJy in g in 2003, so field-star calibration fails;
- r frames where the field-star calibration falls below 0.5;
- two frames with masked pixels on the star and two with failed PSF fits;
- the 2024-05-15 i frame, taken while SN 2024ggi, 2′ away, was near peak.

A free point source fits slightly negative everywhere in this crowded disk. As in the ESO analysis, we subtract each frame's median result at test positions 0.8–4″ from the star. That correction ranges from −0.13 to −1.08 of the 2003 flux, with a median of −0.23.

| Season | Frames | Flux / 2003 | 3σ upper limit |
|---|---|---|---|
| 2014 | 3 (i, z) | −0.43 ± 0.39 | 0.72 |
| 2017 | 4 (z) | −0.19 ± 0.17 | 0.33 |
| 2019 | 1 (z) | +0.10 ± 0.57 | 1.82 |
| 2020 | 2 (i) | −0.12 ± 0.21 | 0.51 |
| 2021 | 1 (i) | −0.34 ± 0.92 | 2.41 |
| 2025 | 7 (i, z) | −0.14 ± 0.11 | 0.20 |
| **All** | **18** | **−0.16 ± 0.08** | **0.09** |

All 18 frames together give −0.16 ± 0.08 of the 2003 flux, with χ²/ν = 0.47. The 3σ upper limit of 0.09 means the star is at least 2.6 mag fainter in i and z than in 2003. In absolute terms that is fainter than about M_i = −3.3 AB, before extinction. No season shows a recovery. The 2014 frames come about 1.5 years after the end of the disappearance window, and they already show no star, although they are short (40–60 s) and give a weak limit.

The residuals in the figure show the same thing by eye. After subtracting the 2003 scene, a dark hole remains at the star in both epochs.

**Caveat.** The combined value sits about 2σ below zero even after the local-offset correction, so some bias from the crowded background may remain. It does not change the result: the 2003 level (1.0) lies about 14σ above the mean.

## Hubble before April 2001

We queried the ESA eHST archive for every Hubble observation within 6′ of the star up to 2001-04-27 (547 entries) and tested each footprint for the star's position.

| Date | Instrument, program | Result |
|---|---|---|
| 1993-07-25 | FOC | misses by 55″ |
| 1994-08-17 | WFPC2 F606W, GO 5446 (2 × 80 s) | misses: 52 px (about 5″) off the WF2 chip in both exposures, checked on the c0m files |
| 1994-12 to 1995-02 | WFPC2, Cepheid program GO 5397 | misses by about 37″ |
| 1998-05-04 | NICMOS, GO 7849 | misses by 74″ or more |
| 2000-12-29, 2001-01-01 | WFPC2, GO 8584 | misses by 130″ or more |
| 2001-04-27 | WFPC2 F658N, GO 8591 | **contains the star**: the earliest real Hubble image of it |
| 2001-04-27 | WFPC2 F218W, F255W, F300W, F336W, GO 8816 | footprint contains the star, but these are Earth-flat calibrations |

The program 8816 frames (F218W 500 s, F255W 160 s, F300W 0.3 s, F336W 0.18 s) have TARGNAME = EARTH-CALIB and IMAGETYP = ECAL. WFPC2 took them of the sunlit Earth for flat-fielding while Hubble was pointed near NGC 3621, so the archive assigns them a sky footprint. Their illumination is uniform, they carry no flux calibration (PHOTFLAM = 0), and none of the 2003 catalogue stars appear in them. They contain no information on the star.

Hubble's earliest image of HSC 44261340 is therefore the 2001-04-27 WFPC2 F658N exposure, which earlier work found quiet (+1.1σ). The next is the ACS F435W/F555W/F814W set from 2003-02-03.

## Still open

ATLAS forced photometry at the star (from MJD 57368, December 2015) has not been measured yet. Eight DECam exposures from March–April 2026 (program 2024B-614257) become public in September 2027. They would extend this light curve to the same epoch as the 2026 Gemini near-infrared images.
