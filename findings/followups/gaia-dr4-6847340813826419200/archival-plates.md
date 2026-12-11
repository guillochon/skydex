---
parent: gaia-dr4-6847340813826419200
id: archival-plates
title: The star was at its normal brightness on all five DSS plates from 1954 to 1994; DASCH is too shallow to tell
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "On the POSS-I (1954), SERC-J (1977), SERC-ER (1992) and SERC-I (1994) plates the star is within 0.14 mag of its pre-event PS1 brightness, so no fade deeper than 0.3-0.6 mag on those dates. Only 12 of 1,942 DASCH plates reach it."
evidence:
  - label: Plates measured
    value: "Five DSS scans: POSS-I O and E (1954-06-30), SERC-J (1977-07-21), SERC-ER (1992-06-05), SERC-I (1994-08-12). Quick V and POSS-II do not cover the field"
  - label: Brightness vs pre-event PS1
    value: "Plate minus PS1: O -0.14 +/- 0.21 (g), E +0.01 +/- 0.16 (r), J -0.08 +/- 0.09 (g), ER -0.11 +/- 0.10 (r), I -0.06 +/- 0.09 (i) mag"
  - label: Against 25 constant comparison stars per plate
    value: "Target minus comparison median: +0.03, +0.14, -0.05, -0.05, +0.02 mag (fainter positive); comparison scatter 0.05-0.18 mag"
  - label: Fade excluded on each date (3 sigma)
    value: "0.64 (POSS-I O), 0.48 (E), 0.26 (J), 0.31 (ER), 0.28 (I) mag. The 2019-2026 event (1.5-3.4 mag) would be obvious on any of them"
  - label: DASCH
    value: "1,942 plate rows 1889-1989; median local limit 13.2. 12 plates reach the star's DASCH magnitude (17.27), none reach 17.57. No constraint on fades"
reproduce:
  command: python3 findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dss_photometry.py <dss_dir>
  files:
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/fetch_dss.py
      label: Download of the DSS cutouts and the PS1 DR2 field catalogue
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dss_photometry.py
      label: Plate photometry, local PS1 calibration with colour term, leave-one-out errors, comparison-star control
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dss_photometry.csv
      label: Result per plate
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dss_photometry.json
      label: Full result per plate (both apertures, calibration, controls)
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dss_photometry_out.txt
      label: Output of the run reported here
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dasch_query.py
      label: DASCH light curves of the target and comparison stars (daschlab)
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dasch_analysis.py
      label: DASCH depth counts, detections and comparison-star check
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dasch_target_lc.csv
      label: DASCH light curve of the target (APASS refcat match)
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/dasch_analysis.json
      label: DASCH counts and detections
    - path: findings/followups/gaia-dr4-6847340813826419200/code/archival-plates/make_figure.py
      label: Figure
  data_inputs: "STScI Digitized Sky Survey cutouts, Pan-STARRS1 DR2 mean catalogue (MAST), DASCH data release 7 via daschlab 1.1.0"
---

## Findings

The parent finding shows a 4.2-year flat Gaia baseline before the 2019 fade. Here I ask what the star did before the modern surveys and whether the plates show an earlier fade. The answer from the Digitized Sky Survey is that **the star was at its pre-event brightness on every plate that reaches it: 1954, 1977, 1992 and 1994.** The Harvard plates (DASCH) are too shallow to say anything.

![DSS cutouts of the star on five plates from 1954 to 1994, and its brightness relative to the pre-event level from 1890 to 2026: DSS plates, DASCH limits, Gaia DR4 G, r-band points from the parent finding and ASAS-SN g monthly means.](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/gaia-dr4-6847340813826419200/assets/archival-plates/dss_plates_lightcurve.png)

Top: 80″ cutouts, north up, east left; the ticks mark the star. Bottom: brightness relative to the pre-event level, fainter down. Squares are the DSS plates. Grey symbols are DASCH, shown only for the 90 plates whose limit comes within 0.5 mag of the star. On the right are Gaia DR4 G, the r-band points from the parent finding, and the ASAS-SN g monthly means from the [lightcurve-extension-2026](https://skydex.org/gaia-dr4-6847340813826419200#followup-lightcurve-extension-2026) follow-up.

**DSS plates.** Each value is the plate magnitude minus the star's PS1 DR2 mean magnitude in the matching band (PS1 observed in 2010–2014, before the fade). Positive means fainter on the plate.

| Plate | Mid-exposure (UT date, MJD) | Emulsion / filter | PS1 band | Plate − PS1 (mag) | Comparison stars | Target − comparison median (mag) |
| --- | --- | --- | --- | ---: | ---: | ---: |
| POSS-I O, A3VD | 1954-06-30, 34923.38 | 103aO | g | −0.14 ± 0.21 | 64 | +0.03 |
| POSS-I E, A2MC | 1954-06-30, 34923.40 | 103aE / plexi | r | +0.01 ± 0.16 | 67 | +0.14 |
| SERC-J, 04NW | 1977-07-21, 43345.59 | IIIaJ / GG395 | g | −0.08 ± 0.09 | 61 | −0.05 |
| SERC-ER (AAO-SES), A0I4 | 1992-06-05, 48778.66 | IIIaF / RG610 | r | −0.11 ± 0.10 | 67 | −0.05 |
| SERC-I, A37B | 1994-08-12, 49576.57 | IVN / RG715 | i | −0.06 ± 0.09 | 67 | +0.02 |

Errors are the scatter of the comparison stars' leave-one-out residuals. The last column compares the star with the 25 comparison stars nearest it in magnitude, each calibrated without itself. Those stars scatter by 0.18, 0.15, 0.09, 0.05 and 0.06 mag on the five plates. The star differs from their median by at most 0.14 mag, which is within 1σ on every plate.

**Earlier fades.** None is seen. A fade deeper than 3 times the error would show on each plate: 0.64 mag (POSS-I O), 0.48 (E), 0.26 (J), 0.31 (ER) and 0.28 mag (I). The modern event put the star 1.5–3.4 mag down for at least seven years (2019 to November 2026). An event like it on any of these dates would be obvious. The reddening seen in 2019 (BP−RP 1.21 to 2.48) would also show as a large g or r deficit. Instead the g, r and i plates all agree with the PS1 colours.

**DASCH.** The position is on 1,942 Harvard plates from 1889.5 to 1989.7. The star's DASCH reference magnitude (APASS match 0.16″ away, roughly B) is 17.27, and the median local limiting magnitude is 13.17. Only 90 plates reach within 0.5 mag of the star, and 12 reach it (limits 17.27–17.45, all 1935–1949). None goes 0.3 mag deeper. So **DASCH cannot detect a fade of this star**; at 3.4 mag down it would be about 20.7, three magnitudes beyond the deepest plate.

## Checks

- **Two apertures.** A 6″ aperture gives the same result within 0.04 mag on every plate (PS1 minus plate +0.11, −0.01, +0.04, +0.11, +0.06 mag, against +0.14, −0.01, +0.08, +0.11, +0.06 with the adopted 4″).
- **Neighbours.** The nearest PS1 stars are r = 17.74 at 14.1″ and r = 15.73 at 22.0″. They are outside the 4″ aperture, and the background annulus (30–45″) avoids them. Both are resolved on every cutout.
- **Saturation.** The star's peak is 0.55–0.95 of the brightest pixel on the plate, so it is close to the non-linear regime on POSS-I E and SERC-ER. The calibration uses only stars within 1.5 mag of the target, so they share any non-linearity. The two apertures agree there too.
- **DASCH detections.** The star has 15 DASCH magnitudes. Five, on 1936–1951 plates, lie within 0.75 mag of 17.27 (16.59–17.10); these are near-limit detections. The other ten are 1.0–6.5 mag too bright, on plates whose limits are 11.3–17.5. Comparison stars of the same brightness show the same thing: the two at 17.6 and 17.8 have 14 and 18 such too-bright values and at most one detection near their own magnitude. These are spurious matches, not outbursts.
- **DASCH detection rate.** On the 12 plates that reach 17.27 the star is detected once. The comparison star closest in DASCH magnitude (17.17) is detected on 5 of its 27 such plates. If the detection chance per plate were 5/27, one or fewer detections out of 12 would happen 32% of the time. This is not evidence of a fade.

## Limits

- **Cadence.** There are four dates (the two POSS-I plates are from the same night). The gaps of 23, 15 and 2 years could hide an event as long as the modern one. The plates rule out a fade on those dates only, not a recurrence between them.
- **Surveys not covering the field.** The DSS has no Quick V plate here. At this declination the second-epoch plates are the UK Schmidt SERC-J, SERC-ER and SERC-I, not POSS-II. SuperCOSMOS and other plate archives (for example ESO-R or extra UK Schmidt epochs) were not checked.
- **Bands.** O and J are compared with PS1 g, E and ER with r, and I with i. Each fit has a linear colour term, so the small band differences are absorbed for normal stars. A dusty star with an unusual colour would not be fully corrected, but that would not hide a fade of half a magnitude.
- **DASCH.** At this brightness, the Harvard plates constrain only brightenings of more than about 4 mag, and only on half of the plates. Even on the 12 deepest plates, a non-detection does not mean a fade.

## Data and reproduction

DSS cutouts (20′, FITS) from the STScI `dss_search` service, surveys `poss1_blue`, `poss1_red`, `poss2ukstu_blue`, `poss2ukstu_red`, `poss2ukstu_ir`. `phase2_gsc1` and `phase2_gsc2` returned the same SERC-J and SERC-ER plates, and `quickv` returned nothing. The PS1 DR2 mean catalogue is from MAST within 0.17°. Comparison stars are PS1 point sources (PSF − Kron i < 0.05) with r < 20 and no PS1 source within 15″ less than 4 mag fainter. The calibration fits a line in instrumental magnitude plus a linear colour term (g−r, r−i or i−z), clipped at 3σ. Mid-exposure times follow the POSS-I (start clock in decimal hours plus half the exposure) and UK Schmidt (mid-exposure clock) conventions. The DSS images are licensed CC BY-NC-SA 4.0 and are not committed. DASCH light curves come from daschlab 1.1.0 using the APASS refcat. All queries were run on 2026-12-10.

```sh
cd findings/followups/gaia-dr4-6847340813826419200/code/archival-plates
uv run --no-project -q --with astropy,requests python fetch_dss.py dss/
uv run --no-project -q --with astropy,photutils,numpy python dss_photometry.py dss/
uv run --no-project -q --with daschlab,numpy python dasch_query.py dasch_session/ .
uv run --no-project -q --with astropy,numpy python dasch_analysis.py dasch_session/
uv run --no-project -q --with numpy,matplotlib,astropy,reproject python make_figure.py dss/
```

Produced with AI assistance (Claude Code). Credit: Rhys Sullivan (@RhysSullivan) for the finding and its Gaia and optical tables; Tim Lantin (@timlantin) for the ASAS-SN table. Data: the Digitized Sky Survey (STScI, from Palomar Observatory and UK Schmidt Telescope plates), Pan-STARRS1 DR2 (MAST), and DASCH (Harvard College Observatory).
