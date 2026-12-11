---
parent: wise-warm-dust-sun-like-stars
id: archival-plates
title: "Harvard and DSS plates, 1889-2000, show no dimming or trend in the four warm-dust stars"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "DASCH (25-184 usable plates per star, 1889-1983) and 20 DSS plates (1954-2000) show no dip, faint year or trend in any of the four stars. Fades of 0.20-0.35 mag lasting 1-5 yr would have been found; smaller ones would not."
evidence:
  - label: Data checked
    value: "DASCH (daschlab 1.1, APASS refcat, 8 comparison stars per star); DSS POSS-I, POSS-II, UK Schmidt, AAO and Quick V plates, calibrated on Gaia DR3 synthetic B, V, R, I"
  - label: Plates that reach each star
    value: "DASCH plates with a local limit at or below the star's Gaia B: 136, 193, 991 and 595 (J0528+7810, J0623+0053, J1655-5949, J2221-0909). Usable after cuts: 25, 33, 184 and 44"
  - label: DASCH scatter
    value: "0.071, 0.165, 0.084 and 0.093 mag; comparison stars 0.058-0.151 mag. No plate is more than 0.5 mag faint; no 1-yr or 5-yr median is flagged as faint"
  - label: Fade limits (90% recovery)
    value: "1-yr fade: 0.25 mag (J0528+7810, 3 yr) and 0.20 mag (J1655-5949, 11 yr). 5-yr fade: 0.30, 0.30, 0.20 and 0.35 mag"
  - label: Long-term trend (DASCH)
    value: "J1655-5949 -0.25 +/- 0.06 mag/century, but its comparison stars span -0.44 to +0.36; J2221-0909 -0.08 +/- 0.12. No significant trend"
  - label: DSS plates
    value: "20 plates, 1954-2000. No star is more than 0.10 mag fainter than its Gaia DR3 synthetic magnitude on any plate (errors 0.06-0.21 mag), after halo (J0623+0053) and crowding (J1655-5949) checks"
reproduce:
  command: "python3 findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/make_figure.py"
  files:
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/targets.py
      label: Gaia DR3 positions and magnitudes of the four stars
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dasch_fetch.py
      label: DASCH light curves of each star and 8 comparison stars (daschlab, APASS refcat)
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dasch_analysis.py
      label: Quality cuts, ensemble zero-point, faint-bin search, fade injection, trends, missing detections
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dss_plates.py
      label: DSS plate photometry on Gaia DR3 synthetic photometry, with crowding and halo controls
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/make_figure.py
      label: Four-panel plate light-curve figure
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dasch_lightcurve.csv
      label: DASCH points after cuts and zero-point (stars and comparison stars)
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dasch_summary.json
      label: DASCH statistics, bins, injection results, trends and missing detections (adopted cut)
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dasch_summary_allseries.json
      label: The same with the wide-field patrol plates included (check)
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dss_plates.csv
      label: DSS plate magnitudes
    - path: findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dss_plates.json
      label: DSS plate headers, photometry, crowding twins and halo controls
  data_inputs: "DASCH (daschlab 1.1), STScI and ESO DSS cutout servers, Gaia DR3 TAP"
---

## Findings

The question was whether any of the four stars dimmed, dipped or drifted in the optical over the last century, as a large mass of warm dust might cause. The plates show none of this. They can only see fades of about 0.2 mag (17% of the light) or more, lasting a year or longer. Shallower or shorter dimming would go unseen.

The stars are faint for plates. Their Gaia DR3 synthetic B magnitudes are 15.29 (J0528+7810), 15.35 (J0623+0053), 13.74 (J1655-5949) and 14.45 (J2221-0909). DASCH holds 2,949-3,409 plates of each field. The local limit reaches the star's B on 136, 193, 991 and 595 of them. Only J1655-5949 is well sampled.

![Plate light curves of the four stars](https://raw.githubusercontent.com/guillochon/skydex/followup-wise-warm-dust-sun-like-stars-plates/findings/followups/wise-warm-dust-sun-like-stars/assets/archival-plates/plates_lightcurves.png)

Δm is positive when the star is fainter than normal. Blue: DASCH single plates and 5-yr medians. Grey: 5-yr medians of the comparison stars. Orange: DSS plates, labelled by band. Open squares are DSS values before the halo (J0623+0053) and crowding (J1655-5949) corrections described below.

**DASCH method.** For each star, we fetched the light curves of the star and of 8 APASS comparison stars within 20′ (B within 0.6 mag and B−V within 0.4 mag of the star, isolated). We kept detections on the narrow-field telescopes (plate scale ≤ 210″/mm) with no blend, defect or standard DASCH quality flags. We also required the plate's local limit to be at least 0.5 mag fainter than the star. On each plate, the median offset of at least 3 comparison stars sets the zero-point. Each comparison star was calibrated against the others, so it serves as a control.

| Star | Usable DASCH plates | Years | Robust σ (mag) | Comparison σ (mag) | Plates > 0.3 mag faint | 1-yr fade found 90% | 5-yr fade found 90% | Trend (mag/century) |
|---|---|---|---|---|---|---|---|---|
| J0528+7810 | 25 | 1917-1946 | 0.071 | 0.063-0.109 | 0 | 0.25 (3 yr) | 0.30 (2 bins) | too few bins |
| J0623+0053 | 33 | 1927-1955 | 0.165 | 0.065-0.106 | 0 | no year with ≥ 5 plates | 0.30 (3 bins) | −0.30 ± 0.60 |
| J1655-5949 | 184 | 1889-1952 | 0.084 | 0.067-0.151 | 1 (0.5%) | 0.20 (11 yr) | 0.20 (10 bins) | −0.25 ± 0.06 |
| J2221-0909 | 44 | 1894-1983 | 0.093 | 0.058-0.116 | 1 (2.3%) | 1 year only | 0.35 (5 bins) | −0.08 ± 0.12 |

- **No faint plate or faint year.** No usable plate shows any star more than 0.5 mag fainter than its median. The fraction more than 0.3 mag faint (0-2.3%) lies inside the comparison stars' range (0-9.4%). We flag a 1-yr or 5-yr bin (≥ 5 plates) if its median is more than 0.1 mag faint and more than 3σ. No bin is flagged for any star.
- **Fade limits.** We added a fade of fixed depth to every plate in one calendar bin and asked whether that bin would be flagged. The "found 90%" columns give the smallest depth (in 0.05 mag steps) flagged in at least 90% of the bins with ≥ 5 plates. A 0.20 mag fade removes 17% of the light, and a 0.35 mag fade 28%.
- **No long-term trend.** A straight line through the 5-yr medians gives the slopes in the table (negative means the star was fainter early). J1655-5949 has a formal slope of −0.25 ± 0.06 mag/century, but the slopes of its 7 comparison stars, measured the same way, span −0.44 to +0.36 (rms 0.25). So this slope is within the plate-to-plate systematics. The other slopes are within 1σ of zero.
- **Missing detections.** On plates that reach 0.5 mag below the star's median and detect at least 3 comparison stars, the star is missing on 0 of 31 (J0528+7810), 7 of 293 (J1655-5949) and 1 of 64 (J2221-0909) plates. Those rates (0-2.4%) match the comparison stars' (0-12.8%). J0623+0053 is missing on 35 of 80 plates, but 31 of the 35 are on the 10-inch Metcalf (mf) plates, where it is detected only twice. On the 8-inch Bache (b) plates it is missing on 3 of 33. A G = 8.7 star lies 47″ to the south, and on the mf plates its image swallows J0623+0053. This is a blend, not a fade.

**DSS plates.** We measured each star on every DSS plate in an 8″ aperture. Each plate was calibrated on 12-70 isolated Gaia DR3 stars within 1.5 mag of the star, with a BP−RP colour term. The normal magnitude is the star's Gaia DR3 synthetic magnitude in the plate's band. Errors are the comparison stars' leave-one-out scatter. Values below are plate minus normal; positive means fainter.

| Star | Plates (date, band, Δm in mag) |
|---|---|
| J0528+7810 | POSS-I O 1954 Oct 6, B −0.16 ± 0.11; POSS-I E 1955 Jan 14, R +0.01 ± 0.08; Quick V 1983 Nov 7, V +0.09 ± 0.11; POSS-II J 1997 Mar 7, B +0.03 ± 0.08; POSS-II F 1997 Mar 8, R −0.01 ± 0.08; POSS-II N 1999 Jan 22, I −0.06 ± 0.09 |
| J0623+0053 | POSS-I O 1955 Nov 18, B −0.05 ± 0.07; POSS-I E 1955 Nov 18, R +0.05 ± 0.13; SERC-EJ 1983 Jan 5, B +0.10 ± 0.13 (halo-corrected; −0.39 before); POSS-II F 1990 Oct 28, R −0.04 ± 0.10; POSS-II J 1991 Jan 19, B +0.04 ± 0.11 (halo-corrected; −0.18 before); POSS-II N 1991 Nov 13, I −0.04 ± 0.08 |
| J1655-5949 | SERC-J 1976 Aug 19, B −0.27 ± 0.21; SERC-I 1991 Aug 13, I −0.27 ± 0.08; AAO-R 1993 Apr 1, R −0.28 ± 0.14 (crowding twins: −0.19, −0.05 and −0.11) |
| J2221-0909 | POSS-I O 1954 Aug 26, B −0.07 ± 0.13; POSS-I E 1954 Aug 26, R −0.05 ± 0.10; SERC-EJ 1983 Sep 12, B −0.04 ± 0.13; SERC-ER 1989 Sep 24, R −0.02 ± 0.06; SERC-I 2000 Sep 22, I −0.02 ± 0.07 |

- **No plate shows a fade.** After the two corrections below, no star is more than 0.10 mag fainter than normal on any of the 20 plates. On a single night, these plates would reveal a fade deeper than about 3σ, or 0.2-0.6 mag.
- **J0623+0053 and the bright neighbour.** On the deep blue SERC-EJ and POSS-II J plates, the halo and diffraction spike of the G = 8.7 star 47″ south cross the star and make it look 0.39 and 0.18 mag too bright. We measured three blank positions at the same distance from the bright star: the mirror point and ±90°. In the same aperture they hold 17-20% (SERC-EJ) and 7-11% (POSS-II J) of the star's flux. Subtracting their mean gives +0.10 (range +0.06 to +0.16) and +0.04 (−0.01 to +0.11) mag. On the other four plates the blank positions hold −5% to +9%.
- **J1655-5949 and crowding.** The star lies in a crowded field. Gaia DR3 sources within 15″ add 10% of its G-band flux, and the isolated comparison stars have no such neighbours. It looks 0.27-0.28 mag bright on all three plates. Stars within 1 mag of it in G with similar crowding ("crowding twins", 17 per plate) look 0.05-0.19 mag bright, with a scatter of 0.15-0.33 mag. So the offset is consistent with crowding. In any case it is a brightening, not a fade.
- The ESO DSS2 scans and the GSC "phase2" products are the same plates again and are counted once. The STScI server has no Quick V plate for J0623+0053, J1655-5949 or J2221-0909, and POSS-I does not reach J1655-5949.

## Checks and limits

- **J0528+7810 needs a relaxed cut.** All 42 of its narrow-field DASCH detections, and those of its comparison stars, carry the BIN_DRAD_UNKNOWN flag (no measured radial-distortion correction in that part of the plate). The adopted cut leaves no points. We therefore allowed that one flag for this star and its comparison stars. The 25 points that remain come from the ir, mc and md series.
- **Wide-field plates (check).** Adding the patrol and meteor cameras (plate scales up to 1,446″/mm) raises the counts to 45, 33, 225 and 166 points. J2221-0909 then runs to 1990 with σ = 0.115 mag, no flagged bin, and 0.30 mag fade limits for 1-yr (12 yr) and 5-yr bins. J1655-5949 gains one flagged 5-yr bin, 1900-1904 at 0.12 ± 0.02 mag faint (14 plates). Given the comparison stars' false-alarm rate, the chance of at least one such bin is 14.5%. In the adopted narrow-field set, the same bin is 0.09 ± 0.03 mag and is not flagged. Its neighbour of G = 13.3 at 25″ merges with it on those cameras. We do not count this bin as a detection.
- **Sensitivity.** For scale, the dust re-emits 1.4-7.3% of each star's light (parent page). A screen that blocked that fraction of the light would dim the star by 0.015-0.08 mag, below what the plates can see. The plates rule out deep (≥ 0.2-0.35 mag) fades lasting a year or more, mainly from 1889 to 1955, and deep single-night fades on the 20 DSS dates. After 1955, the usable DASCH set holds only two plates (J2221-0909, 1979 and 1983). The plates say nothing about fades shallower than about 0.2 mag.
- **Passbands.** DASCH magnitudes are photographic B. The DSS plates cover B, V, R and I.
- **Identity.** TYC 1962-296-1 on the parent page is the known blend used to test the centroid method. It is not one of the four stars and was not measured here.

## Data and reproduction

Run the scripts from `code/archival-plates/` in this order: `dasch_fetch.py` (about 5 minutes), `dasch_analysis.py`, `dss_plates.py`, `make_figure.py`. Each script's docstring gives its `uv run` line. `DASCH_MAX_SCALE=5000 python dasch_analysis.py` writes the wide-field check (`dasch_summary_allseries.json`). The raw DASCH light curves and the DSS cutouts are downloaded again and not committed; the DSS images are licensed CC BY-NC-SA 4.0. [DASCH light-curve table (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dasch_lightcurve.csv) · [DSS plate photometry (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dss_plates.csv) · [DASCH summary (JSON)](https://github.com/macrogrants/skydex/blob/main/findings/followups/wise-warm-dust-sun-like-stars/code/archival-plates/dasch_summary.json)
