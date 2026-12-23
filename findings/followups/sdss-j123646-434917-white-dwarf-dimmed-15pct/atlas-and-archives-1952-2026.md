---
parent: sdss-j123646-434917-white-dwarf-dimmed-15pct
id: atlas-and-archives-1952-2026
title: No repeat of the white dwarf's dimmings through December 2026, and tighter dates for 2012
kind: follow-up
author: James Guillochon (@guillochon)
date: '2026-12-23'
summary: ATLAS, ZTF and BASS/MzLS images show no repeat of either dimming from December 2015 to December 2026, apart from the known 2018 event. New Pan-STARRS measurements show the 2012 event had begun by 10 January 2012 and was over by 3 January 2013.
evidence:
- label: ATLAS
  value: 907 nights, 2015-12-09 to 2026-12-22. Deepest dip outside 2018 is 2.8σ; 13 comparison stars reach 2.8 to 4.0σ
- label: Since June 2025
  value: 101 ± 1% of normal in ATLAS (to 2026-12-22) and 100 ± 1% in ZTF images (28 nights, 2025-11-08 to 2026-02-05)
- label: A 2012-like dip (45%, 135 days)
  value: ATLAS recovers 84% if it fell before the 2018 event, 99% in 2018-2025 and 100% since June 2025
- label: 2012 event
  value: 'Normal on 2011-05-20 (97 ± 12%), faint on 2012-01-10 (46 ± 11%), normal on 2013-01-03 (121 ± 15%): 140 to 594 days long'
- label: 1952 plates
  value: Missing from the red plate of 1952-08-22 but present on the blue plate from the same night; unexplained
images:
  figure: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/assets/atlas-and-archives-1952-2026/figure.webp
  figure_caption: 'Top: brightness since 2010, as a percentage of normal; the two dimmings are labelled. Bottom left: the 2012 event with the new Pan-STARRS nights in orange. Bottom right: share of artificial dips, placed at random times since mid-2025, that ATLAS would have detected; seasonal gaps hide many of the short ones.'
reproduce:
  command: cd findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/ && uv run --with numpy --with pandas --with matplotlib --with pillow python make_figure.py
  data_inputs: ATLAS forced photometry (fallingstar-data.com); Pan-STARRS1 DR2 warps (MAST); ZTF light curves and science images (IRSA); BASS/MzLS images (NOIRLab Astro Data Archive); Digitized Sky Survey (STScI); Gaia DR3
  files:
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/README.md
    label: What each file is, and the method
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/summary.json
    label: Quoted numbers
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/star_nights.csv
    label: ATLAS at the star, by night
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/atlas_results.json
    label: ATLAS dip search at the star and controls
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/atlas_injections.csv
    label: ATLAS injection tests
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/ps1_critical.csv
    label: Pan-STARRS on the nights that date the 2012 event
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/bass_mzls.csv
    label: BASS/MzLS nights
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/ztf_new_nights.csv
    label: ZTF images after the light-curve release
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/plate_joint.txt
    label: 1952 plates against other white dwarfs
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/make_figure.py
    label: Makes the figure
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/atlas_analyze.py
    label: ATLAS dip search
  - path: findings/followups/sdss-j123646-434917-white-dwarf-dimmed-15pct/code/atlas-and-archives-1952-2026/ps1_cal.py
    label: Pan-STARRS calibration
---

## Findings

- **No repeat found.** ATLAS observed the star on 907 nights from 9 December 2015 to 22 December 2026. Outside the 2018 event, its deepest dip in any 20- to 120-day window is 2.8σ. The same search on 13 comparison stars of similar brightness gives 2.8 to 4.0σ, so this is noise.
- **Newer ZTF data agree.** The public light curve ends in June 2025. We measured 52 later public images on 28 nights, from 8 November 2025 to 5 February 2026: the star is at 100 ± 1% of normal.
- **What could have been missed.** We added artificial dips at random times to the star's own ATLAS data. Since June 2025, ATLAS recovers every 45% dip lasting 135 days (similar to 2012). It recovers 77% of 15% dips lasting 135 days, but only 28% of those lasting 43 days, the shortest length allowed for 2018. Most losses fall in the yearly gaps of about three months. Before the 2018 event the figures are 84%, 36% and 15%.
- **2016 and 2017.** BASS and MzLS images on eight nights between 10 February 2016 and 13 April 2017 have the star within 0.08 mag of its Pan-STARRS brightness, and within 3% of its own average in each band.
- **The 2012 event is better dated.** The first follow-up used catalogued Pan-STARRS detections. Measuring the images themselves adds three nights:

| Night | Band | Brightness (% of normal) | Comparison stars: median, scatter |
|---|---|---|---|
| 2011-05-20 | y | 97 ± 12 | 91, 14 |
| 2012-01-10 | y | 46 ± 11 | 89, 12 (none of 10 as faint) |
| 2013-01-03 | y | 121 ± 15 | 98, 15 |

The star was therefore faint for at least 140 days (10 January to 29 May 2012) and at most 594 days, if this was one continuous event. The earlier limits were 135 and about 750 days.

## Inconclusive

- **The 2018 event in ATLAS.** ATLAS has the star at 89 ± 4% of normal during the event, as expected for a 15% dip. But one of the 13 comparison stars reads 88 ± 5% in the same window, so this is not an independent confirmation. ATLAS has no data between MJD 58348 and 58447, so the recovery remains unobserved.
- **16 June 2011.** Two Pan-STARRS z frames 14 minutes apart give 37 ± 13% and 96 ± 19%. Detector gaps hide 40 to 50% of the star's light in both, so they do not show whether the event had begun.
- **22 August 1952.** The star is missing from the red Palomar plate (signal-to-noise 1.6, where white dwarfs of its brightness and colour give about 7). None of 46 other white dwarfs on that plate falls as far below expectation. On the blue plate from the same night it is within the normal range (18, expected 21 ± 2). No single fade fits both plates well: blue allows at most about 0.5 mag, and red needs more. Such losses also happen without a dimming: 3 of the 46 white dwarfs are missing or far too faint on the blue plate. We do not count this as a dimming.

## Other old data

The star is normal on the 1988 blue and February 1992 red Palomar plates and in SDSS on 26 March 2003 (g = 19.43, against 19.42 in Pan-STARRS). The 1983 V plate and January 1992 infrared plate are too shallow to test a dip like 2012's. Catalina's light-curve service returned nothing for this star or for a test position on 22 December 2026, and Pan-STARRS frames from 27 February to 30 June 2012 have the star on masked pixels.

## Limits

- ATLAS brightness is measured relative to reference images that changed twice (near MJD 58417 and 58882). A fade lasting most of a reference period would be partly hidden.
- A G = 16.2 star lies 15″ away. Two empty positions at the same distance from it show no false dips (deepest 3.1 and 3.7σ). A third shows a false 7σ dip in 2026, but it is also 17″ from a G = 14.5 star, which is 33″ from the target.
- The ATLAS threshold (4.0σ) is the deepest dip among the comparison stars, so a real dip shallower than the recovery figures above could remain.

Credit: the star and its 2018 dimming are Varun Mathur's finding; the 2012 event is Haden Wasserbaech's. This follow-up was done by James Guillochon with Claude (Anthropic), which wrote the code, ran the analysis and drafted the text. Data: ATLAS (Tonry et al. 2018; Smith et al. 2020; Shingles et al. 2021), ZTF (IRSA), Pan-STARRS1 DR2 (MAST), BASS and MzLS (NOIRLab), Digitized Sky Survey (STScI), SDSS, Gaia DR3 (ESA/Gaia/DPAC).
