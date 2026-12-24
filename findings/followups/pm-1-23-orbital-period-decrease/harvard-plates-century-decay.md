---
parent: pm-1-23-orbital-period-decrease
id: harvard-plates-century-decay
title: Harvard plates show PM 1-23 has been losing one second a year since the 1920s
kind: follow-up
author: James Guillochon (@guillochon), with Claude (Anthropic)
date: 2026-12-24
summary: Harvard plates from 1926-1952 show the PM 1-23 signal at the longer period a steady decrease predicts. One parabola links 1926-2026 with no lost cycles, at -1.02 s/yr. That rules out a third body and light-curve drift as the main cause.
evidence:
  - label: New data
    value: 218 Harvard plate magnitudes (1926-1952), Pan-STARRS1 (2010-2014), SkyMapper (2014-2021); ASAS-3 and ASAS-SN re-timed together
  - label: Period on the plates
    value: 1.26380 d near 1938 (half-orbit signal 0.631898 d); steady decrease predicted 1.26375 d; today 1.2628 d
  - label: Strength on the plates
    value: chi-square gain 45; highest of 300 scrambled sets 33; highest of 19 neighbour stars 27
  - label: Curvature, three separate old data sets
    value: ASAS-SN alone -2.43 ± 0.21; with ASAS-3 -2.50 ± 0.09; with Harvard -2.456 ± 0.006 min/yr²
  - label: Period change, all data
    value: -1.02 s/yr; next-best cycle count is worse by 100 in chi-square
  - label: Third body
    value: would need a 230 km/s velocity change since 1938 and a companion above 10,000 solar masses
images:
  figure: findings/followups/pm-1-23-orbital-period-decrease/assets/harvard-plates-century-decay/figure.png
  figure_caption: "Top: arrival times against a fixed clock, with one parabola. Middle: what is left after subtracting it. Bottom: period search in the Harvard plates alone. The peak near 0.6330 d is the one-year alias."
reproduce:
  command: python findings/followups/pm-1-23-orbital-period-decrease/code/harvard-plates-century-decay/joint.py fit
  data_inputs: "DASCH DR7 light curves (Harvard), ASAS-3 V, Pan-STARRS1 DR2 detections, SkyMapper DR4 photometry, ASAS-SN Sky Patrol V3 ID 46341494"
  files:
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/harvard-plates-century-decay/README.md
      label: Steps, conventions and choices
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/harvard-plates-century-decay/timings.csv
      label: Timing of every block, 1926-2026
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/harvard-plates-century-decay/harvard_points.csv
      label: The 218 plate magnitudes used
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/harvard-plates-century-decay/harvard_scan.py
      label: Plate period search and controls
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/harvard-plates-century-decay/joint.py
      label: Joint timing fit with free cycle counts
---

## Findings

**The question.** The parent finding saw the period shrink over 11 years. The first follow-up preferred a steady decrease to a third star, but that rested on ASAS-3 periods alone. I looked for older data that could decide it.

**The signal is on the Harvard plates.** The star is about magnitude 14.7 on blue plates. I searched 218 magnitudes from 1926 to 1952 for a period, allowing the period to change. The strongest peak is at 0.631898 d (half the orbit). A steady decrease at the modern rate, extended 80 years back, predicts 0.631877 d. Today's value is 0.631398 d, and the plates show nothing there.

- The gain in chi-square is 45. In 300 scrambled copies the highest peak anywhere was 33. Near the predicted period it was 20.
- Nineteen neighbour stars of similar brightness give at most 27 anywhere, and 11 near the predicted period.
- The mf-series plates alone, the other series alone, the plates before 1938 and those after 1938 each peak within 0.00004 d of 0.6319 d.
- The size of the variation on the plates is 0.95 times that in ASAS-SN g.

**One parabola fits the whole record.** I used ASAS-SN light-curve shapes to time every block of data and let the number of missed cycles be free.

| Data used | Curvature (min/yr²) |
|---|---:|
| ASAS-SN 2015-2026 alone | -2.43 ± 0.21 |
| ASAS-SN + ASAS-3 (2001-2009) | -2.50 ± 0.09 |
| ASAS-SN + Harvard (1926-1952) | -2.456 ± 0.006 |
| All, with Pan-STARRS1 and SkyMapper | -2.460 ± 0.004 |

This is -1.02 seconds per year. Any other cycle count is worse by at least 100 in chi-square. A cubic term is not needed: it lowers chi-square by 0.2, and the rate has changed by less than about 10% in 85 years. Pan-STARRS1 fills the 2010-2014 gap and lies on the curve (+22 ± 14 and -4 ± 26 min).

**It is not a third body.** The period has changed by 84 s since 1938. If that were light travel time, the binary's velocity along our line of sight would have changed by 230 km/s. A circular outer orbit that does this needs a companion of more than 10,000 solar masses. A third body could still add small ripples.

**It is not a drifting light-curve shape.** Shape changes can move the timing by at most one cycle. The timing has moved by more than 12 orbits from a fixed clock. Magnetic cycles in a companion star change periods by about one part in 100,000, not one part in 1,300, and they reverse.

**What could shrink the orbit this fast?** The orbit shrinks on a timescale of 107,000 years. The masses are not measured, so I assume 0.6 solar masses for the hot star and 0.5 to 2 for the companion.

| Cause | What it needs | My odds |
|---|---|---:|
| Gas leaving through the outer Lagrange point or a disk | 1 to 2.5 millionths of a solar mass a year | 50% |
| Transfer from a heavier companion to the hot star | 3 to 5 millionths of a solar mass a year | 25% |
| Tides spinning up a star out of step with the orbit | lasts only about a thousand years | 15% |
| Something else, or a mix | | 10% |

Magnetic braking is at least 1,000 times too weak and gravitational waves over a million times too weak. A fast wind from the hot star widens the orbit. The odds are my judgment, not a calculation.

**Forecast.** Against a clock that keeps the November 2026 period, dips should come 3 min early in January 2028, 11 min in 2029 and 24 min in 2030. If the decrease stopped now, the offset would stay near zero. Timing jitter is about 8 min, so 2030 is the first useful date.

**Caveats.**
- The two halves of the orbit look alike. Three ASAS-3 blocks and two plate blocks fit the opposite half slightly better (by 0.2 to 2.8 in chi-square). The joint fit settles the count.
- The smallest blocks scatter most: 1926 (4 plates) is off by 390 min and late 2009 (9 points) by 450 min. ASAS-3 scatters more than its errors allow.
- I set the time blocks and error floors after seeing the data. I did not re-time TESS.
- There are no data from 1952 to 2000 here, so a brief change in that gap that later reversed is possible.
- The orbital period of 1.2628 d comes from earlier work. The cause remains open.

**What would decide the cause.** Full-orbit spectra would give both masses, show whether the companion fills its Roche lobe, and show slow gas leaving the binary (narrow H-alpha or infrared lines).

Catalina and SuperWASP public servers returned no data for this star. Claude (Anthropic) did the analysis and drafting. This work uses DASCH, ASAS, ASAS-SN, Pan-STARRS1 and SkyMapper data.
