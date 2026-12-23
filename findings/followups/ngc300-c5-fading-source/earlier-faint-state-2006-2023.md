---
parent: ngc300-c5-fading-source
id: earlier-faint-state-2006-2023
title: "c5 was already faint in 2006–07, so its 2014 brightness was a temporary state; it faded between December 2014 and November 2015"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "Short archival exposures show c5 faint in 2006–07, still bright in October and December 2014, and faint again from 2015 to 2023. The 2014 Hubble image caught a temporary bright state. Repeats are neither shown nor ruled out."
evidence:
  - label: "Before 2014"
    value: "Mosaic-2, 2006-09-04: r = −0.24 ± 0.45 μJy against 2.03 in 2014. I, i and z frames from 2006–07 combined: 0.60 ± 0.62 μJy against 3.82. No constant comparison star is as low in either."
  - label: "Still bright after Hubble"
    value: "DECam r, 2014-10-20: 1.85 ± 0.40 μJy. DECam z, 2014-12-11: 4.39 ± 0.72 μJy. Both match the 2014-06-30 Hubble level."
  - label: "Fade"
    value: "DECam z drops by 3.57 ± 0.86 μJy between 2014-12-11 and 2015-11-18; none of 35 comparison stars drops as much. An r frame of 2015-08-17 is already faint (0.47 ± 0.53 μJy)."
  - label: "Later"
    value: "Twelve DECam nights from 2015-11 to 2018-08 average 0.64 ± 0.20 μJy with the neighbor fitted too. VST r stack from 2023: 0.82 ± 0.22 μJy, 40% of the 2014 level."
  - label: "Data trap"
    value: "50 of 75 NOIRLab frames, including all the deep ones, have c5 under a bright star's saturation trail or off the usable detector. The calibrated images hide this by interpolation."
images:
  figure: findings/followups/ngc300-c5-fading-source/assets/earlier-faint-state-2006-2023/lightcurve.webp
  figure_caption: "Flux of c5 relative to its 2014-06-30 Hubble level (dashed line). Only frames with observed pixels at c5 are used. Error bars are the scatter at blank positions. These are single-star fits; the August 2018 point is raised by the variable neighbor 0.71″ away, and a two-star fit gives 0.10 ± 0.12."
  figures:
    - src: findings/followups/ngc300-c5-fading-source/assets/earlier-faint-state-2006-2023/stamps.webp
      caption: "Top: data. Middle: the 2014 Hubble scene blurred to each image, with c5 at its 2014 brightness. Bottom: data minus every star except c5. c5 (circle) shows in October and December 2014 only, with a weak residual in 2023. Each panel is about 10″ wide in detector orientation, which differs between cameras. The white strip is a masked saturation trail."
reproduce:
  command: "python3 findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/recurrence.py"
  data_inputs: "Public CTIO Mosaic-2 and DECam frames with their data-quality masks (NOIRLab Astro Data Archive), VST/OmegaCAM r stack ADP.2026-04-23T07:57:33.459 (ESO), Hubble ACS program 13515 (MAST). The recurrence test and figures need only the committed files."
  files:
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/README.md
      label: "What each file does and which inputs it needs"
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/frames.csv
      label: "Every NOIRLab frame, used or rejected, with fluxes"
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/nightly.json
      label: "Nightly and grouped fluxes with controls"
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/injections.json
      label: "Artificial-star recoveries"
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/recurrence.py
      label: "Periodic-model test"
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/figures.py
      label: "Makes both figures from the committed files"
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/stamps.json
      label: "Image stamps used in the second figure"
    - path: findings/followups/ngc300-c5-fading-source/code/earlier-faint-state-2006-2023/scene_fit.py
      label: "Scene-model photometry"
---

## What this adds

The parent finding asks whether the 2014 Hubble visit caught a transient, and whether c5 varies repeatedly. The earlier follow-up `spitzer-jwst-muse-xagb-audit` covers Spitzer, JWST, MUSE and the luminosity. Neither has optical photometry of c5 before 2014, or between June 2014 and 2018. We searched the archives for ground-based images that fill those gaps.

## Light curve

Fluxes are in μJy. For I, i and z they are on the Hubble F814W scale, where c5 was 3.82 in 2014. For r, the 2014 level is 2.03, a mix of 72% F606W and 28% F814W. V is compared with F606W, where c5 was 1.34. The first flux fits c5 alone. The second also lets the red neighbor 0.71″ away vary.

| Date | Data | c5 | c5, neighbor free | 2014 level | Stars as low as c5 |
|---|---|---|---|---|---|
| 2006-09-04 | Mosaic-2 r, 20 s | −0.24 ± 0.45 | −0.28 ± 0.55 | 2.03 | 0 of 44 |
| 2006-09 to 2007-08 | Mosaic-2 I, i, z, five frames, 10–60 s | 0.60 ± 0.62 | −0.08 ± 0.77 | 3.82 | 0 of 37 |
| 2007-08 | Mosaic-2 V, three frames, 10–60 s | 0.44 ± 0.62 | 0.86 ± 0.73 | 1.34 | 8 of 37 |
| 2014-10-20 | DECam r, 90 s | 1.85 ± 0.40 | 1.99 ± 0.51 | 2.03 | 17 of 44 |
| 2014-12-11 | DECam z, 90 s | 4.39 ± 0.72 | 3.68 ± 0.82 | 3.82 | 26 of 37 |
| 2015-08-17 | DECam r, 90 s | 0.47 ± 0.53 | 0.02 ± 0.67 | 2.03 | 0 of 44 |
| 2015-11-18 | DECam z, 90 s | 0.82 ± 0.46 | 0.72 ± 0.47 | 3.82 | 0 of 35 |
| 2016-08 to 2017-01 | DECam i, four nights | 0.64 ± 0.24 | 0.82 ± 0.28 | 3.82 | 0 of 35 |
| 2018-08-14 | DECam z, 2 × 120 s | 2.10 ± 0.43 | 0.37 ± 0.46 | 3.82 | 0 of 35 |
| 2023-07 to 12 | VST r stack, 3.5 h | 0.82 ± 0.22 | 1.02 ± 0.18 | 2.03 | 0 of 44 |

- **2014 was not c5's normal level.** In 2006–07 it was well below its Hubble brightness, in r and in the combined red bands. The gap is 5σ in both using blank-position noise. Using the scatter of constant stars instead, it is 2.4σ in r and 3.7σ in the red bands.
- **The bright state lasted more than five months,** from 2014-06-30 to 2014-12-11.
- **c5 then faded within about 11 months.** The z-band pair is the firm test. The r frame of 2015-08-17 suggests the fade was over within about eight months of December 2014.
- **We found no second bright state.** c5 was faint on every later night with useful precision.

## Does it repeat?

A constant source is ruled out (χ² = 131 for 21 degrees of freedom). A regular period is neither shown nor excluded. We fitted a repeating light curve to the neighbor-free fluxes for periods from 150 to 3,000 days. Good fits exist in every range, short and long, and a single bright episode fits too. The seasonal gaps and the gap from 2007 to 2014 are the reason. The Spitzer record in the earlier follow-up is the better guide to variability during that gap.

## What it means

These data argue against a long-lived bright star that vanished after 2014. The optical source was faint years earlier, brightened, and returned to a similar level. That fits the dusty long-period variable proposed in the earlier follow-up. A one-time eruption or a clearing in the dust would also fit. Photometry alone doesn't separate these, and we have no spectrum. On its own, this light curve doesn't exclude a star that brightened briefly before a final event.

## What we checked

- **Method.** Each frame is fitted with the 2014 Hubble scene blurred to its seeing, plus a free source at c5, so the free term measures the change since 2014.
- **Errors.** They come from the same fit at 150 blank positions per frame. About 40 Hubble stars of similar brightness go through the same steps.
- **Artificial stars.** Stars of 2 μJy, built from each frame's own star images and added at c5, come back at 83–104% in the 11 frames tested. That includes four of the 2006–07 frames.
- **Neighbor.** It is variable, so we fitted it separately. In August 2018 it accounts for an apparent rise in c5.

## A trap in the archive images

A bright star just south of c5 leaves a saturation trail through c5's position in longer exposures. The NOIRLab pipelines fill the trail by interpolation, so c5 looks faint whether or not it was. Our first pass fell for this in the 2006 i, r and z frames and in several DECam nights. We then applied the pipelines' data-quality masks to all 75 frames. That left 25, all with exposures of 120 s or less, and only those are used here.

## Other data

- **X-ray.** The nearest source in the Chandra (CSC 2.0) and XMM-Newton (4XMM-DR13) catalogs is 28–29″ away and unrelated. eRASS1 has nothing within 60″. We did not measure an upper limit at c5.
- **1987 plate.** GSC 2.3 lists an infrared-plate source 0.25″ from c5. On the scanned plate it is only 1.2σ, and 14% of random positions are as bright, so we treat it as noise.
- **1999 and 2004.** Raw WFI and Mosaic-2 frames are affected by streaks, bleed trails or low depth. We do not use them.
- **Name.** X the blend of c5 and its neighbor as NGC_300-2130, class BSG. We found no published variability for it.

## Gaps and limits

- The 2006–07 result rests on short exposures. At 3σ it only requires c5 to have been about 1.5 times fainter than in 2014 in the red bands.
- c5 is redder than most stars in the scene, and the z fluxes are not corrected for this. The z-band comparison uses the same camera and filter, so the fade does not depend on it.
- Not measured: VST i-band visits from 2012 and 2023–2025 (the ESO archive was not responding), VIMOS 2010, NEWFIRM 2025–26. The 2012 VST-ATLAS images are the most useful next step, because they fall between the faint and bright states.
- We did not use proprietary JWST data.

## Data and analysis

Based on public data from the NOIRLab Astro Data Archive (CTIO Mosaic-2 and DECam), the ESO archive (VST/OmegaCAM) and MAST (Hubble ACS). Anthropic Claude ran the searches and measurements and drafted this note. James Guillochon takes responsibility for it.
