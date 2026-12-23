---
parent: tic-102613566-red-dwarf-dipper
id: ptf-tess-atlas-2009-2026
title: TIC 102613566 was already dipping in 2011, and TESS recorded the December 2019 dip
kind: follow-up
author: James Guillochon (@guillochon)
date: '2026-12-23'
summary: PTF images show three secure dips in 2011-2012, one a 27% fade within 90 minutes. TESS and ATLAS trace the December 2019 dip over about 15 days. The star also brightens briefly, probably in flares. Eleven secure dips show no period.
evidence:
- label: New dips, 2011-2012 (PTF)
  value: 7 Jul 2011 (53 ± 6% of normal, g), 28-29 Jun 2012 (81 and 87%, R) and 24 Sep 2012 (down to 73%, R). Comparison stars pass the same limit on 0 of 5,838 nights
- label: Fastest change
  value: 102 ± 3% to 73 ± 2% of normal in 87 minutes on 24 Sep 2012; none of 15 comparison stars faded by more than about 5%
- label: December 2019 (TESS)
  value: More than 10% faint for 14.8 days (3 to 18 Dec), deepest near 11 Dec at 18 to 28% of normal
- label: Brightenings
  value: The star passes the same limit upwards on 25 nights, by up to 22% in red bands; two PTF cases fade within the hour, like flares
- label: Period and clustering
  value: None found for 11 secure dips (chance probabilities 0.75 and 0.76 against shuffled dates)
images:
  figure: findings/followups/tic-102613566-red-dwarf-dipper/assets/ptf-tess-atlas-2009-2026/figure.webp
  figure_caption: 'Top: brightness since 2009 as a percentage of normal. Small symbols are ordinary nights in red bands; large filled symbols are secure dips and large open symbols are candidates (any band). Bottom left: December 2019 in TESS (black), with ATLAS (squares), ZTF (triangles) and Gaia (diamonds); grey lines are TESS positions the same distance from the bright neighbour. Bottom right: three PTF images on 24 September 2012, with comparison stars in grey.'
reproduce:
  command: cd findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/ && uv run --with numpy --with pandas --with matplotlib --with pillow python make_figure.py
  data_inputs: PTF level-1 images and ZTF science images (IRSA); ZTF light curves (SNAD); ATLAS forced photometry (fallingstar-data.com); TESS full-frame images (MAST TESScut); Pan-STARRS1 DR2 detections (MAST); Digitized Sky Survey (STScI); Gaia DR3 and the parent entry's Gaia DR4 epochs
  files:
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/README.md
    label: Method and file guide
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/make_figure.py
    label: Rebuilds the figure
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/joint.py
    label: Dip rule, mirror test, period and clustering tests
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/mirror.py
    label: Exposures and other bands on bright nights
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/flares.py
    label: PTF frames on bright nights
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/ap_phot.py
    label: Aperture photometry on PTF and ZTF images
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/im_cal.py
    label: Image calibration
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/forced.py
    label: PSF-fit cross-check
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/atlas_submit.py
    label: ATLAS requests
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/atlas_analyze.py
    label: ATLAS nights and controls
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/tess_all.py
    label: TESS difference photometry
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/tess_test.py
    label: TESS nulls and injections
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/inject.py
    label: Dip injections
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/colour.py
    label: Dip colours
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/tables.py
    label: Summary tables and edge speed
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/plates.py
    label: Sky-survey plates
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/youth.py
    label: Youth indicators
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/targets.py
    label: Control positions
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/star_nights.csv
    label: Nightly brightness of the star
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/events.csv
    label: Dip events
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/joint.json
    label: Counts and tests
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/atlas_results.json
    label: ATLAS per position
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/atlas_controls.json
    label: ATLAS control counts
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/injections.csv
    label: Injection results
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/colours.csv
    label: Same-night g and r
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/tess_6h.csv
    label: TESS 6-hour medians
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/tess_tests.json
    label: TESS checks
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/ptf_2012_09_24.csv
    label: PTF frames of 24 September 2012
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/ptf_bright_nights.json
    label: PTF frames of bright nights
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/targets.csv
    label: Control positions
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/plates.json
    label: Plate results
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/youth.json
    label: Youth results
  - path: findings/followups/tic-102613566-red-dwarf-dipper/code/ptf-tess-atlas-2009-2026/summary_parts.json
    label: TESS, PTF and edge-speed numbers
---

## Findings

- **The dips go back to at least 2011.** We measured the star on 803 Palomar Transient Factory (PTF) images from December 2009 to January 2013:

| Date | Band | Brightness (% of normal) | Notes |
|---|---|---|---|
| 2011-07-07 | g | 53 ± 6 | one image; 96 ± 4 in R a day later |
| 2012-06-28, 29 | R | 81 ± 2, 87 ± 3 | also in PTF's own catalogue |
| 2012-09-24 | R | 102 ± 3, 81 ± 3, 73 ± 2 | three images in 87 minutes; normal the next night |

- **TESS recorded the December 2019 dip.** The bright neighbour hides the star in ordinary TESS photometry, but not in difference images. The fade began about 3 December, passed half its depth on 7 December, reached its minimum near 11 December and was over by 19 December. ATLAS, ZTF and Gaia follow the same curve to about 5% of the star's light. At minimum TESS gives 18% of normal and ATLAS 28 ± 5%; TESS had just resumed after a gap.
- **The 2021, 2022 and October 2025 dips are real.** The entry called them close to the limit or probable. ZTF g shows all three (69 ± 6%, 48 ± 5% and 68 ± 6% of normal).
- **One more shallow dip.** On 18 January 2024 the star was at 87 ± 2% in ATLAS, and ZTF had it faint the same night in both r (89 ± 2%) and g (84 ± 4%).
- **Some dips are short.** On 24 October 2024 ZTF had the star at 64 ± 3% in r and 59 ± 9% in g. ATLAS had it back at 100 ± 6% about four hours later.

## The star also brightens

Turning our dip limit upside down, the star is too *bright* on 25 nights. On 2 February and 17 July 2012 PTF caught it fading back within the hour (131% to 118%, and 117% to 109%) while comparison stars stayed steady. Most other cases are in blue bands, some with r normal within hours. Flares would explain this, though a few ATLAS nights show no decay.

This matters for the dips. Outside December 2019, ZTF r has 11 dip nights and 6 bright ones, and ATLAS o has two of each. A shallow dip in one band on one night is therefore not secure. We call a dip secure only if it is deeper than every brightening (22% in red, 42% in g), or is seen in a second band or survey the same night, or on two consecutive nights. Eleven events pass. Four are candidates: 6 September 2012, 15 September 2019, 12 December 2025 and 18 December 2026 (ATLAS, 83 ± 3%). We set this rule after seeing the data.

## No period, and colours that do not settle the dust question

The 11 secure dates show no period between 5 and 2,000 days and no more clustering than random dates from the same observing nights. So few dates could easily hide a loose period.

The dips seen by ZTF in both g and r within hours are, on average, 1.17 ± 0.16 times as deep in g as in r (in magnitudes, 11 shallow pairs). That lies between grey (1.0) and ordinary interstellar dust (about 1.4). The one December 2019 pair gives 0.75 ± 0.22, in line with the nearly grey Gaia result. Flares would make dips look greyer than they are.

## What this suggests

These are inferences, not measurements.

- **Something may orbit close in.** A straight, opaque edge must move at 34 km/s or more to cover 27% of a 0.4-solar-radius star in 87 minutes. For 0.41 solar masses that means within about 0.3 au on a circular orbit, or about 0.6 au on a very stretched one. At that speed, a cloud causing the 15-day dip would be roughly 80 stellar diameters long. Dust clumps fit; a planet does not.
- **Cool dust is not ruled out.** AllWISE gives only upper limits at 12 and 22 µm.
- **No clear sign of youth.** Gaia's Hα index is weakly in emission compared with 1,020 similar stars (1.7σ). The number of stars sharing its motion within 4° is ordinary (18, against 3 to 21 for rotated motions). Its radial velocity is unknown.

## Older data

Pan-STARRS shows no dip on 29 nights from 2010 to 2015. On sky-survey plates from 1954 (red), 1993 (red) and 1997 (infrared) the star is within about 0.2 mag of the expected brightness, so a fade deeper than about 0.5 mag is excluded on those dates.

## Limits

- Most short dips are missed. A one-day dip had a 27% chance of being observed at all since 2018, and 32% in PTF.
- Comparison stars pass the dip limit on 4 of 6,077 ZTF r nights and 5 of 5,401 g nights. In ATLAS o, eight comparison stars and two blank positions beside the bright neighbour pass the limit 0 times in either direction on 5,162 nights.
- PTF catalogue "fades" of up to 1.4 mag in 2010 are detector-edge artefacts and vanish in our photometry.
- In TESS, artificial dips came back at 91 to 105% strength. Quiet sectors gave false signals of up to 29% of the star's light, so the 25% fade TESS shows on 9-15 December 2022 supports the ZTF dip but does not prove it.

Credit: the star and its dips from 2019 to 2025 are Danielius Stasiulis's finding. This follow-up was done by James Guillochon with Claude (Anthropic), which wrote the code, ran the analysis and drafted the text. Data: PTF and ZTF (IRSA, SNAD), ATLAS (Tonry et al. 2018; Smith et al. 2020; Shingles et al. 2021), TESS (MAST), Pan-STARRS1 DR2 (MAST), Digitized Sky Survey (STScI), Gaia (ESA/Gaia/DPAC).
