---
parent: tic-447960604-transit-candidate
id: second-set-of-dips
title: The three unconfirmed dips look like transits of a second object
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-26
summary: The three extra TESS dips look real, come from within about 3 arcsec of the star, and fit one repeating object of about 0.72 Jupiter radii. Its period is 51.9, 77.9, 155.7 or 311.5 days. It is a candidate only.
images:
  figure: findings/followups/tic-447960604-transit-candidate/assets/second-set-of-dips/six_dips.png
  figure_caption: 'Top: the three published transits. Bottom: the three extra dips. Points: 30-minute medians, neighbours’ light not removed. Lines: one transit model fitted to each row.'
evidence:
  - label: Data checked
    value: TESS Sectors 8, 9, 35, 36, 62, 89, 110 and 111, new photometry from TESScut pixels
  - label: Extra dips
    value: BTJD 1566.268, 3746.725 and 4369.657 (each +/- 0.008), about 8 to 10 ppt deep
  - label: Duration
    value: 6.6 +/- 0.3 h (published object, same code, 7.6 +/- 0.2 h)
  - label: Radius
    value: 0.87 +/- 0.05 times the published object, so about 0.72 Jupiter radii
  - label: Periods left
    value: 51.91, 77.87, 155.74 or 311.49 d
  - label: Chance of a shared period
    value: about 3% for three unrelated dips
  - label: Next dates to test
    value: 2027-01-16 01:46 UTC (51.9 d) and 2027-02-11 00:44 UTC (77.9 d), allow a few hours
reproduce:
  command: cd findings/followups/tic-447960604-transit-candidate/code/second-set-of-dips && python3 dips.py fetch && for s in fits scan aliases duration images neighbours; do python3 dips.py $s; done && python3 figure.py
  files:
    - path: findings/followups/tic-447960604-transit-candidate/code/second-set-of-dips/dips.py
      label: Photometry, transit fits, dip scan, period tests and difference images
    - path: findings/followups/tic-447960604-transit-candidate/code/second-set-of-dips/figure.py
      label: Figure and table of the light curve around the six dips
    - path: findings/followups/tic-447960604-transit-candidate/code/second-set-of-dips/timing_shifts.py
      label: Three-body check of the size of timing shifts
    - path: findings/followups/tic-447960604-transit-candidate/code/second-set-of-dips/results.txt
      label: Output of every test
    - path: findings/followups/tic-447960604-transit-candidate/code/second-set-of-dips/dip_windows.csv
      label: Light curve around the six dips
  data_inputs: TESScut cutouts from MAST, fetched by dips.py
---

## Plain-language summary
The parent entry noted three extra dips in this star's light and left them unconfirmed. They look like real transits, and all three may come from a second object, a little smaller than the first.

## Methods
I measured the star again from the public TESS images with new code, and fitted each set of three dips with one transit model. Errors come from putting the fitted dips back into other stretches of the same sectors. I also scanned every sector for other dips, located the dimming with difference images, and compared nearby pixels. Claude (Anthropic) did the analysis and drafting under my direction.

## Results
**The published candidate holds up.** All three 109-day transits are recovered, with the middle one again more than an hour early.

**The extra dips look real.** Apart from two features beside data gaps or scattered light, the six dips are the six deepest in the eight sectors. The extra three are centred 1 to 3 arcsec from the star. Pixels on nearby stars show no matching dip, though some brighten by up to 8 ppt.

**They fit one period.** The gaps between them are 7 and 2 times 311.49 days, but the middle dip is 62 ± 14 minutes late. Three unrelated dips would match some shared period this well about 3% of the time, so one object is likely but not certain.

| Period (d) | Result |
|---|---|
| 311.49, 155.74, 77.87 | allowed |
| 103.83 | fits the data, but too close to the 109-day orbit to be stable for giant planets |
| 62.30 | ruled out: no transit in Sector 62 (1.3 ± 0.7 ppt) |
| 51.91 | allowed, but the dips are 1.8σ longer than a circular orbit permits |
| 44.50 to 11.98 (311.49/7 to 311.49/26) | ruled out: at least one missing transit each |

## Discussion
A 51.9-day orbit would sit near a 2:1 ratio with the 109-day one. In a simple simulation with two planets of about half a Jupiter mass on circular orbits, their pull shifts the transits by about one to three hours. That is the size of both timing offsets, but it does not prove the link. At the same masses, 77.9 and 155.7 days give shifts of many hours, so those periods would need lighter planets.

There is still no mass for either object, and a blended eclipsing binary closer than about 3 arcsec is not excluded. The radius assumes the same share of neighbours' light for both objects.

This analysis opened Sector 111, which the parent author had set aside for predictions sealed beforehand. It ends at BTJD 4390.35, before the next dip for any period left here. Its one deep feature, at BTJD 4377.67, sits at the edge of a data gap and is probably an artefact.

The best test is photometry good to a few ppt from South Africa, then Chile, on 2027-01-16 and 2027-02-11. The star is above 30 degrees at mid-dip from South Africa on both nights. All periods left except 311.5 days also predict a dip near 2027-04-29 21:40 UTC.
