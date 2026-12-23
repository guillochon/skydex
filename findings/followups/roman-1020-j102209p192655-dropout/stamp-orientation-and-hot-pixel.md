---
parent: roman-1020-j102209p192655-dropout
id: stamp-orientation-and-hot-pixel
title: "Stamps are labelled north up but south is up; the two dots near the source are a hot pixel"
kind: correction
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "The seven Roman stamps have north and south swapped. The two dots near the source come from hot detector pixel WFI01 (2893, 3645), not from the sky. Neither changes the case that the source is real."
images:
  figure: findings/followups/roman-1020-j102209p192655-dropout/assets/stamp-orientation-and-hot-pixel/dots_explained.webp
  figure_caption: "Red circles: where WFI01 pixel (2893, 3645) looked in each exposure. Rows: the finding's stamp; the same coadd with north up; exposure 3 alone (orange = flagged unusable); the reprocessed coadd, where the dots are gone. Panels are 4.5 arcsec wide, east left, in time order."
evidence:
  - label: Stamp orientation
    value: "With south up and east left, the stamps match their source coadds with correlation 0.83 to 0.84 in all seven filters. As labelled (north up, east left) the correlation is -0.05 to 0.06."
  - label: Coadd orientation
    value: "All 12 Legacy Surveys DR10 sources tested within about 30 arcsec fall on Roman F158 light. None do if north and south are swapped, so the coadd coordinates are right and the stamps are flipped."
  - label: The two dots
    value: "They follow one detector pixel in all seven filters. The pixel is flagged hot and unusable there, and also in 10 exposures where it points 200 to 290 arcsec away."
  - label: Reprocessed images
    value: "Peak at the dots: 14 to 16 sigma in six filters and 4 sigma in F184 in the pipeline 1.0.2 coadds; no more than 3.6 sigma in the 1.2.0 coadds."
reproduce:
  command: "python3 findings/followups/roman-1020-j102209p192655-dropout/code/stamp-orientation-and-hot-pixel/check_stamps.py OUTPUT_DIR"
  data_inputs: "Public STScI bucket stpubdata/roman/public/1020: L3 coadds of sky cells 156p18x71y47 and 156p18x53y71, L2 exposures r0102003002001NNN001_0001 to _0004 on WFI01; Legacy Surveys DR10 source positions"
  files:
    - path: findings/followups/roman-1020-j102209p192655-dropout/code/stamp-orientation-and-hot-pixel/check_stamps.py
      label: "Orientation test, hot-pixel test and figure"
    - path: findings/followups/roman-1020-j102209p192655-dropout/code/stamp-orientation-and-hot-pixel/legacy_neighbours.csv
      label: "Legacy Surveys DR10 neighbour positions"
    - path: findings/followups/roman-1020-j102209p192655-dropout/code/stamp-orientation-and-hot-pixel/results.json
      label: "Measured values"
---

## What to correct
- **Stamps.** The seven stamps are labelled north up, east left. They actually have south up and east left, so they are mirror images of the sky. Flipping each one top to bottom fixes it.
- **Dots.** The pair of dots at the upper left of most stamps is not on the sky. The place they mark is about 1.5 arcsec south-east of the source, not north-east.

## What does not change
- The source is still real. It is detected in both exposures in five filters, on pixels far from the hot one in the second exposure, and it remains in the reprocessed images.
- The hot pixel is about 1.5 arcsec from the source, well outside the 0.165 arcsec photometry aperture.
- No position or direction stated in the finding or its follow-ups needs changing. The neighbour directions in the first follow-up agree with the catalogue positions, and its own cutouts are the right way up.

## Why the dots seem to move
The telescope drifted slightly during the visit. The patch of sky seen by the hot pixel shifted by 0.20 arcsec between the first filter (F213, 14:39 UTC) and the last (F087, 17:06 UTC), and the dots shifted with it. The second exposure of the same spot, taken on other pixels, shows nothing there above 2.1 sigma in any filter.

## Why there are two (inferred)
The older processing probably masked the hot pixel but not its neighbours, leaving a spot on either side. This is an inference: the older single exposures were not examined. In the current versions the neighbours are flagged as well.

The analysis was carried out with Claude.
