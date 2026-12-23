---
parent: gaia-dr4-6497287883844626688-southern-wd-dimmers
id: atlas-decam-tess-2013-2026
title: The lead star's fade lasted about six months and has not been seen again since 2022; the third star varies slowly, not every 4 days
kind: follow-up
author: James Guillochon (@guillochon)
date: '2026-12-23'
summary: DECam images show the lead star back to normal by 8 November 2018, and ATLAS sees no repeat from January 2022 to December 2026. ATLAS and Gaia agree that candidate C brightens and fades over years, with no sign of the proposed 4.019-day period.
evidence:
- label: 2018 fade of star A
  value: Began 14 April to 4 May 2018, ended 29 October to 8 November; 178 to 208 days if it was one event
- label: SkyMapper images
  value: 9 frames measured again; faintest 0.71 ± 0.04 mag (r). Change in g−r is −0.035 ± 0.033 mag, so the fade is grey
- label: Repeats of star A
  value: None in 499 ATLAS nights, 2022-01-28 to 2026-12-22. January 2020 to January 2022 is almost unobserved
- label: Star C
  value: ATLAS 60-day averages (those with errors under 4%) run from 83% to 111% of its mean; no 4.019-day signal, where a 3% one would stand out
- label: Star B
  value: Two Gaia dips lasted under 6 hours; no such dip in 130 days of TESS data
images:
  figure: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/assets/atlas-decam-tess-2013-2026/figure.webp
  figure_caption: 'Top: star A since 2013, as a percentage of normal. Middle: its 2018 fade, with new DECam nights in orange. Bottom: star C, as a percentage of its average; the blue band is the range of its ATLAS comparison stars.'
reproduce:
  command: cd findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/ && uv run --with numpy --with pandas --with matplotlib --with pillow python make_figure.py
  data_inputs: ATLAS forced photometry (fallingstar-data.com); DECam images (NOIRLab Astro Data Archive); SkyMapper DR4 images; TESS full-frame images (MAST TESSCut); Gaia DR4 epoch photometry; Digitized Sky Survey (STScI)
  files:
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/README.md
    label: 'What each file is, and the method'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/summary.json
    label: 'Quoted numbers'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/epochs_A.csv
    label: 'Star A: Gaia, SkyMapper and DECam'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/epochs_C.csv
    label: 'Star C: Gaia, SkyMapper and DECam'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/atlas_60d.csv
    label: 'ATLAS 60-day averages, stars and controls'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/atlas_results.json
    label: 'ATLAS dip search, stars and controls'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/atlas_injections.csv
    label: 'ATLAS injection tests'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/a_gaia_fast.json
    label: 'Star A: changes within hours'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/recurrence.json
    label: 'When a copy of the 2018 fade is ruled out'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/b_dips.json
    label: 'Star B: length of each Gaia dip'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/c_detrended.json
    label: 'Star C: test of the 4.019-day period'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/tess_inject_raw.json
    label: 'TESS injection tests'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/make_figure.py
    label: 'Makes the figure'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/atlas_analyze.py
    label: 'ATLAS dip search'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/smphot.py
    label: 'Photometry of SkyMapper and DECam images'
  - path: findings/followups/gaia-dr4-6497287883844626688-southern-wd-dimmers/code/atlas-decam-tess-2013-2026/c_detr.py
    label: 'Star C period test'
---

The entry covers three white dwarfs. We call them A (the lead, Gaia DR4 6497287883844626688), B (6447828827171364224) and C (6570318580033117312), as its catalogue does.

## Star A

- **The May 2018 fade holds up in the images.** We measured the nine SkyMapper frames ourselves, with the star's Gaia position fixed. The star is fainter by 0.28 to 0.45 mag on 4 May, 0.68 to 0.71 on 13 May, and 0.60 to 0.64 on 15 and 19 May. Comparison stars in the same frames have a median change within 0.05 mag, and the worst single one is 0.08. We found no masked pixels near the star and its position matches Gaia's to about 0.3″. A passing asteroid could only add light.
- **The fade is grey.** Averaged over three nights, g−r changed by −0.035 ± 0.033 mag. Ordinary interstellar dust would have reddened the star by about 0.2 mag.
- **Tighter dates.** Gaia last saw the star normal on 14 April 2018 (−0.08 ± 0.06 mag), 20.6 days before the first faint frame. On the way back, Gaia has it 0.06 mag faint on 29 October. New DECam images give 0.040 ± 0.007 mag on 6 November and 0.002 ± 0.006 on 8 November. That makes 178 to 208 days, if this was one event; Gaia did not look often enough to be sure.
- **It also changes within hours.** On 22 July 2018 Gaia has the star 0.09 mag faint and then 0.20 mag faint 4.2 hours later (6.0σ). None of 61 similar pairs before the event exceeds 2.1σ. A drop from 0.18 to 0.05 mag in 1.8 hours on 20 May 2019 is less secure: Gaia's blue photometer shows no fade at either time.
- **The 2019 episode started earlier than its April minimum.** Gaia already has the star 0.067 ± 0.005 mag faint on 4 to 14 March 2019 (7 measurements). It stayed about 0.03 mag faint from June to November.
- **No repeat since 2022.** ATLAS observed the star on 499 nights from 28 January 2022 to 22 December 2026. Its deepest dip in any 1- to 120-day window is 3.5σ (4 ± 1% over 60 days). Four comparison stars and two blank positions give 2.5 to 3.4σ, so this is close to noise.
- **What ATLAS could have missed.** We added artificial dips at random times to the star's own data:

| Depth | 1 day | 7 days | 30 days | 90 days | 180 days |
|---|---|---|---|---|---|
| 10% | 2% | 7% | 49% | 85% | 100% |
| 20% | 4% | 37% | 76% | 95% | 100% |
| 45% | 27% | 62% | 76% | 95% | 100% |

- **When a copy of the 2018 fade is ruled out.** Moving the observed 2018 profile through all the data excludes 99.8% of possible peak dates from 2014 to 2017 and 83% from January 2022 on. Only 3% are excluded between January 2020 and January 2022. A strict repeat every 100 to 1,600 days is excluded, except for a narrow window near 1,401 days that would fall in that gap.

## Star C

- **It varies over months and years, from 17% below its average to 11% above.** ATLAS has 957 nights from October 2016 to December 2026. The star was 13% below its average in late 2018, 6% above in 2019, 7 to 8% above in 2022 and 2023, and 5 to 8% below from 2024 on. Gaia shows the same changes independently: −13% in late 2018 and +7% in mid-2019.
- **The controls are steady.** Six comparison stars of similar brightness stay within 2.1% of their averages in every season since 2022, and within 4% in 2018 and 2019. A blank position as far from the nearby G = 14.3 star as C is stays within 2.1% throughout those years.
- **The 4.019-day period is not supported.** Once the slow changes are removed, ATLAS has no signal at 4.019 days (power 3.0; shuffled data reach 8 to 13). A steady 3% signal added to the data gives 18. The entry's period is in Gaia's 84 measurements (0.06 mag amplitude), but falls to 0.008 mag when each visit's average is removed. That Gaia test is weak, because each visit is short; the ATLAS test is the strong one.
- **The changes are close to grey.** The ratio of orange to cyan change in ATLAS is 0.89 ± 0.09.
- The SkyMapper dip of 15 October 2018 falls inside the slow 2018 minimum. Our own measurement of it is 0.18 ± 0.05 mag in i (the entry has 0.268 ± 0.028) and 0.07 ± 0.02 in g.

## Star B

- **At least two of its dips are short.** On 11 and 20 August 2018 Gaia has the star normal 4.2 hours before and 1.8 hours after a dip of 0.29 and 0.33 mag. Its brighter neighbour, 5.2″ away, changed by 0.05 mag or less.
- **DECam separates the two stars.** None of 26 images from 2014 to 2023 shows a clear dip, including five from inside the 2018 active period (28 and 29 September, 10 October). Gaia caught a dip in only 6 of 14 visits in that period, so this does not contradict it.
- **TESS sees no repeat of hour-long dips.** In 130 clean days over seven sectors (2019 to 2026), the deepest one-hour dip is 18%, and noise produces brightenings of 16%. Artificial 30% dips are recovered 90% of the time at one hour and always at two hours.
- **ATLAS cannot test this star.** Blank positions at the same distance from the bright neighbour show false dips of 6 and 12σ.

## Possible causes (inference, not measured)

A grey fade that starts within three weeks, changes within hours and takes months to clear suits clouds of large dust grains passing in front of star A. This is the entry's preferred explanation. The lack of a repeat means any single orbiting cloud has a period above about 1,600 days, near 1,401 days, or has since dispersed. For star C, slow and irregular changes argue against a dark spot carried round by rotation every 4 days, which was the entry's leading alternative. Changing dust or a changing accretion rate remain possible. Spectra would be the best test for all three stars.

## Limits and what we could not check

- On 11 June 2021 three short DECam frames have star A about 0.09 mag faint. One of 24 comparison stars reaches 0.10, so we do not count it.
- TESS is too noisy for star A: only dips of about 80% lasting an hour or two would show. For star C it would show most 50% dips lasting two to four hours, and we found no credible one; the deep signals in sector 1 fall on known spacecraft jitter.
- Survey plates from 1975, 1991 and 1994 (A) and 1980, 1982 and 1995 (C) show no deep fade. The differences are 0.33 mag or less, but few blue comparison stars were available.
- We found no usable infrared light curve. A and C should be too faint for WISE's single visits, and B is blended. The Catalina light-curve service was offline, and an asteroid query for the May 2018 frames failed.
- ATLAS brightness is relative to reference images. A fade lasting years would be partly hidden.

Credit: the three stars and their dimmings are Ryan Haraki's finding. This follow-up was done by James Guillochon with Claude (Anthropic), which wrote the code, ran the analysis and drafted the text. Data: ATLAS (Tonry et al. 2018; Smith et al. 2020; Shingles et al. 2021), DECam (NOIRLab; includes Dark Energy Survey images), SkyMapper DR4, TESS (MAST), Digitized Sky Survey (STScI), Gaia DR4 (ESA/Gaia/DPAC).
