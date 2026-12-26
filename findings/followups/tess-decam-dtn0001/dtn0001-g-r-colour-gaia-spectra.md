---
parent: tess-decam-dtn0001
id: dtn0001-g-r-colour-gaia-spectra
title: "DTN0001 is red: g − r = 0.84 ± 0.05 after refitting the DECam zero points"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-26
summary: "DECam zero points refitted with Gaia spectra give g − r = 0.835 ± 0.046, not the raw −0.24. It is redder than the Sun and on the red side of the usual TNO colour split. This agrees with J. Gao's earlier 0.83 ± 0.03. Survey plates add no colour."
reproduce:
  files:
    - path: findings/followups/tess-decam-dtn0001/code/dtn0001-g-r-colour-gaia-spectra/README.md
      label: Frames, inputs and order of the scripts
    - path: findings/followups/tess-decam-dtn0001/code/dtn0001-g-r-colour-gaia-spectra/measurements.csv
      label: Magnitudes and colours with errors
    - path: findings/followups/tess-decam-dtn0001/code/dtn0001-g-r-colour-gaia-spectra/phot.py
      label: Photometry and injected sources
    - path: findings/followups/tess-decam-dtn0001/code/dtn0001-g-r-colour-gaia-spectra/controls.py
      label: Zero-point, reddening and faint-star controls, class odds
  data_inputs: "DECam InstCal frames (NOIRLab Astro Data Archive); Gaia DR3 low-resolution spectra (GAVO, ESA); DECaPS DR2; POSS-I scans (SkyView); SDSS DR16"
images:
  figure: findings/followups/tess-decam-dtn0001/assets/dtn0001-g-r-colour-gaia-spectra/dtn0001-colour.webp
  figure_caption: "Top: DTN0001 in g, r and Y, and the empty g/r position in 2019. Bottom left: zero points of field stars from Gaia spectra. Bottom right: g − r of DTN0001 against the two colour groups of the Dark Energy Survey."
evidence:
  - label: g − r
    value: "0.835 ± 0.046 (DECam); about 0.80 ± 0.05 (SDSS)"
  - label: Raw value replaced
    value: "−0.24, from pipeline zero points that are wrong mainly in g"
  - label: Held-out stars
    value: "scatter 0.011 mag in g and 0.008 mag in r"
  - label: Injected sources
    value: "134 pairs, g − r bias +0.001 ± 0.005, scatter 0.042"
  - label: Surface
    value: "red side of the split at SDSS g − r ≈ 0.75, by 1.2 sigma"
  - label: r − Y
    value: "0.60 ± 0.12 (nights 3 days apart); too uncertain to classify"
  - label: Plates
    value: "1954 red plate S/N 4.6, blue plate S/N 2.3: no useful colour"
---

## Findings

- **Credit.** J. Gao, who found this object, had already published g − r = 0.83 ± 0.03 from the same two frames, calibrated on DECaPS stars, and noted the wrong pipeline zero points ([notes](https://github.com/Gaojiapeng/Gaia_DR4_TNO_search/blob/HEAD/results/reconfirm_size.md)). This follow-up tests that value with separate photometry code and a separate calibration, and finds a somewhat larger error.
- **Colour.** The g and r exposures of 2018-08-04 are 92 seconds apart, so rotation does not matter. On zero points from Gaia DR3 spectra of about 90 stars on the same CCD, g = 21.28 ± 0.03, r = 20.44 ± 0.03 and g − r = 0.835 ± 0.046. The error is 0.041 from the measurement and 0.02 for calibration.
- **What it means.** The Sun has SDSS g − r of about 0.45, so a neutral, Sun-coloured surface is ruled out. Excited TNOs divide into neutral and red groups near SDSS g − r = 0.75 ([Schwamb et al. 2019](https://doi.org/10.3847/1538-4365/ab2194)). DTN0001 is at about 0.80 ± 0.05, on the red side by 1.2 sigma.
- **Class odds.** The Dark Energy Survey used the same camera and found two groups, with mean g − r of 0.61 and 0.90 ([Bernardinelli et al. 2025](https://doi.org/10.3847/1538-3881/adc459), Table 1). Our colour favours the redder, "near-infrared faint" group by about 35 to 1, or 18 to 1 if our error is 0.06. That group is rare at high inclination. If only 5-20% of such objects belong to it, the probability is about 65-90%. This is not decisive. Those groups were also defined on smaller objects (H_r 5.5-8.2; this one has H_r of about 3.9).

## Checks

- **Zero points.** Held-out stars scatter by 0.011 mag (g) and 0.008 mag (r). The colour terms are +0.04 and 0.00 per mag of g − r. DECaPS stars give the same g − r to 0.01 mag, though both DECaPS magnitudes are 0.06 mag brighter than the Gaia scale.
- **Reddening.** The field stars are reddened and the object is in front of the dust, so no extinction correction is applied to it. Using only stars bluer or redder than g − r = 0.95, only stars near the object's colour, or a quadratic term changes g − r by at most 0.005 mag.
- **Flux errors.** We added 135 artificial sources of the object's brightness at places with similar neighbours. We chose the smallest aperture (0.6 of the image width) because it had the least scatter and no bias in that test. After correction, the five flux methods give 0.80 to 0.87. Also, 107 real stars of similar brightness match DECaPS g − r with a median offset of 0.000 and a scatter of 0.037 mag.
- **Blending.** Frames of 2019-04-29 show nothing at the g/r position: −20 ± 41 counts in g and −26 ± 37 in r, against 2049 and 1706 for the object. The nearest catalogued star, r = 22.0, is 2.5″ away and changes nothing when fitted together with the object.
- **Y.** Y = 19.79 ± 0.11, calibrated on DECaPS because the Gaia spectra we could fetch stop at 800 nm. A static Y = 21.06 star lies 1.5″ away and was fitted too.
- **Brightness.** r corrected for distance and phase agrees between 2013 and 2018 to 0.03 mag. The 2019 frames (S/N about 10) are 0.05 ± 0.07 mag fainter.
- **Asteroids.** This control was not possible: the only known asteroid that SkyBoT lists in the g and r field is at V = 24.5.

## Photographic plates

- J. Gao lists three plate detections: 1954 (POSS-I E), 1985 and 1987 (ESO-R). All are red plates, so they give no colour alone.
- The 1954 red plate has a blue partner, O 976, from the same night. At the object's place the red plate gives S/N 4.6 and the blue one S/N 2.3, which is not a detection. A colour from this pair would have an error of about 0.5 mag, larger than the 0.3 mag between the two groups.
- As a check, the order of star brightnesses on each plate matches its recorded filter: the red plate follows r and the blue plate follows light bluer than g.

## Open

- An i or z image taken together with r would separate the two groups better than g − r can.
- One g and r pair is one side of the object at one time. A second pair would test for colour changes with rotation.
- Claude (Anthropic) did the analysis and drafting under the author's direction.
