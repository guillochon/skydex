---
parent: gaia24bux-early-rise
id: dss-plates
title: Gaia24bux was bright on the 1953 and 1984 Palomar plates, near its 2024-25 outburst level
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "On six Digitized Sky Survey plates, the star was r = 17.10 +/- 0.14 in 1953 and r = 16.32 +/- 0.12 (Quick V) in 1984, 3-4 mag above its 2018-2022 ZTF level and close to the 2024-25 peak (r 16.49). In 1991 it was at its 2010-2014 PS1 level."
reproduce:
  command: python3 findings/followups/gaia24bux-early-rise/code/dss-plates/dss_plates.py
  files:
    - path: findings/followups/gaia24bux-early-rise/code/dss-plates/dss_plates.py
      label: DSS cutouts, forced photometry, local PS1 calibration, plate limits, controls and checks
    - path: findings/followups/gaia24bux-early-rise/code/dss-plates/dss_plates.json
      label: Full results per plate, with calibration, controls and checks
    - path: findings/followups/gaia24bux-early-rise/code/dss-plates/dss_plates.csv
      label: One row per plate
    - path: findings/followups/gaia24bux-early-rise/code/dss-plates/make_figure.py
      label: Figure script
    - path: findings/followups/gaia24bux-early-rise/code/dss-plates/applause_check.py
      label: Depth of the APPLAUSE DR4 plates at this position
    - path: findings/followups/gaia24bux-early-rise/code/dss-plates/applause_plates.json
      label: APPLAUSE result
  data_inputs: "STScI DSS cutout service (POSS-I O and E, Quick V, POSS-II J, F and N); MAST Pan-STARRS1 DR2 mean catalogue; APPLAUSE DR4 TAP"
evidence:
  - label: Plates measured
    value: "6 DSS plates: POSS-I O and E (1953-10-31), Quick V (1984-08-27), POSS-II N and F (1991-08-05/07), POSS-II J (1997-11-28)"
  - label: 1953 POSS-I E
    value: "r = 17.10 +/- 0.14 (S/N 18); plate limit r 20.24; stars at the 2018-2022 ZTF level (r 20.42) have S/N 1.2-3.3 here"
  - label: 1984 Quick V
    value: "r = 16.32 +/- 0.12 (S/N 21), or g = 17.94 when calibrated against g; 2024-25 ZTF peak r 16.49, g 18.50"
  - label: 1991 POSS-II
    value: "r = 18.79 +/- 0.12 and i = 17.51 +/- 0.10; PS1 2010-2014 mean r 18.57, i 17.50"
  - label: Faint plates
    value: "1953 POSS-I O g = 19.95 +/- 0.30 (marginal, S/N 3.3); 1997 POSS-II J not detected, g > 20.75"
  - label: APPLAUSE
    value: "197 plates 1916-1986 cover the star, but the deepest reaches 14.38 mag: too shallow"
---

## Findings

The question was how bright the star was before the ZTF era, and whether it had earlier outbursts. The Digitized Sky Survey (DSS) has six Palomar plates of this position. The star is detected on four of them, marginally on one, and not on one. [Figure (PNG)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia24bux-early-rise/assets/dss-plates/dss_plates.png)

| Plate | Date | Band | Star | S/N | Plate limit (50%, S/N 3) |
|---|---|---|---|---|---|
| POSS-I E | 1953-10-31 | r | 17.10 +/- 0.14 | 18.4 | 20.24 |
| POSS-I O | 1953-10-31 | g | 19.95 +/- 0.30 (marginal) | 3.3 | 20.03 |
| Quick V | 1984-08-27 | r | 16.32 +/- 0.12 | 21.4 | 20.26 |
| POSS-II N | 1991-08-05 | i | 17.51 +/- 0.10 | 17.1 | 19.93 |
| POSS-II F | 1991-08-07 | r | 18.79 +/- 0.12 | 14.4 | 21.01 |
| POSS-II J | 1997-11-28 | g | not detected, > 20.75 | 2.5 | 20.75 |

Magnitudes are on the Pan-STARRS1 (PS1) system. For comparison, the parent finding gives these modern levels: ZTF r 20.42 and g 21.62 in 2018 to mid-2022, and r 16.49 and g 18.50 at the 2024-25 peak. The PS1 DR2 mean for 2010-2014 is g 20.19, r 18.57, i 17.50.

- **1953: bright.** On the POSS-I E plate the star is r = 17.10 +/- 0.14. That is 3.3 mag brighter than the 2018-2022 ZTF level and 0.6 mag fainter than the 2024-25 peak. Five stars at the 2018-2022 level (r 20.38 to 20.43) give S/N 1.2 to 3.3 on this plate, so the star could not have been near that level. The POSS-I O plate, taken the same night, shows only a marginal source (g = 19.95 +/- 0.30). That colour, g - r of about 2.9, is redder than the g - r of about 2.0 that ZTF measured in outburst. The O calibration is the weakest here (see the checks), so this colour is uncertain.
- **1984: bright.** On the Quick V plate the star is r = 16.32 +/- 0.12 when the plate is calibrated against PS1 r, or g = 17.94 when it is calibrated against g. Either way it is as bright as the 2024-25 peak or brighter, and about 4 mag above the 2018-2022 level.
- **1991: at the 2010-2014 level.** The POSS-II F and N plates, two nights apart, give r = 18.79 +/- 0.12 and i = 17.51 +/- 0.10. These match the PS1 2010-2014 means (r 18.57, i 17.50) within 0.22 mag.
- **1997: faint in g.** The star is not detected on the POSS-II J plate (S/N 2.5), so g > 20.75. That is at least 0.56 mag fainter than the PS1 mean and is consistent with the 2018-2022 ZTF level (g 21.62).

So yes, the plates show earlier bright states. On two of six dates, 1953 and 1984, the star was within about 0.6 mag of its 2024-25 outburst peak. None of the detections is as faint as the 2018-2022 ZTF level. That level now looks like the low end of a star that has varied by 3 to 4 mag for at least 70 years, rather than a long-term quiescent level.

## Checks and limits

- **Calibration.** Each plate is calibrated on PS1 stars in the same 20 arcmin cutout. These are stars with S/N above 5 and no PS1 neighbour within 8 arcsec brighter than 1.5 mag fainter than the star itself. A cubic fit gives a first estimate. A straight line plus a colour term is then fitted to stars within 1.0 mag of that estimate: 176 stars on POSS-I E, 113 on Quick V, 396 on POSS-II F, 423 on POSS-II N, but only 14 on POSS-I O. The errors are the scatter of the calibration stars' leave-one-out residuals.
- **Same-magnitude controls.** On each plate with a detection, five isolated PS1 stars closest in magnitude to the star were put through the same steps. Their plate magnitudes are within 0.46 mag of their PS1 values (0.46 on Quick V, 0.34 on POSS-I E, 0.20 on POSS-II F, 0.17 on POSS-II N), and their S/N (13.6 to 24.2) is similar to the star's.
- **Aperture and colour.** Changing the aperture radius by 0.75x and 1.5x moves the detections by at most 0.12 mag (POSS-I E, Quick V, POSS-II N), and by up to 0.24 mag on POSS-II F. Dropping the colour term moves them by at most 0.10 mag. The star's colour was taken as its PS1 mean. If it was 0.4 mag redder, the result moves by 0.05 mag (POSS-I E), 0.12 mag (Quick V), 0.10 mag (F) or 0.21 mag (N). The POSS-I O result is not robust: the colour term is large (1.05 per mag of g - r), and the checks range from g = 19.34 to 19.95.
- **Right object.** The light centroid lies 0.38 to 0.69 arcsec from the PS1 position on Quick V and the POSS-II plates, and 1.88 arcsec on POSS-I E. The same-magnitude controls are offset by 1.53 to 2.51 arcsec on POSS-I E, so that offset belongs to the plate's coordinate solution, not to the star. PS1 lists no object with three or more detections within 8 arcsec of the star.
- **H-alpha.** The POSS-I E (103aE, red plexiglass) and POSS-II F (IIIaF, RG610) bands include H-alpha, which young stars often emit. Strong emission can make a star look a few tenths of a magnitude brighter in these bands than in PS1 r. It cannot explain 3 mag. Quick V (IIaD, GG495, about 495-600 nm) does not include H-alpha, and it gives the brightest result.
- **Cadence.** Each plate is one night. The plates cannot say how long the 1953 and 1984 bright states lasted, or whether they were outbursts like 2024 or shorter excursions.
- **Not usable.** APPLAUSE DR4 (German plate archives) has 197 plates of this position from 1916 to 1986. Their deepest calibrated limit is 14.38 mag, with a median of 11.61. That is too shallow even for the 2024-25 peak. DASCH (Harvard plates) was not tried. Its plates are generally shallower than the Palomar Schmidt plates.

## Data and reproduction

The DSS cutouts come from the STScI DSS server. They are licensed CC BY-NC-SA 4.0, so they are not committed; the script downloads them to a git-ignored folder. The PS1 DR2 mean catalogue comes from the MAST catalogs API. Run `dss_plates.py` with astropy, numpy, scipy, requests and photutils, then `make_figure.py` (adds matplotlib, reproject and pillow), from the script folder. [Results per plate (JSON)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia24bux-early-rise/code/dss-plates/dss_plates.json) · [Table (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia24bux-early-rise/code/dss-plates/dss_plates.csv) · [Analysis script](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia24bux-early-rise/code/dss-plates/dss_plates.py)
