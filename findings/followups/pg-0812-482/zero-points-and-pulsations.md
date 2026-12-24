---
parent: pg-0812-482
id: zero-points-and-pulsations
title: The dark companion holds up, but the velocity evidence is weaker and the subdwarf pulsates
kind: correction
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "Gaia alone still gives a dark companion of about 1.45 Suns. SDSS-V BOSS blue velocities are 12-25 km/s too red. Corrected, they fit the orbit better, but the velocity evidence drops from 8.9 to about 3-4.5 sigma. The subdwarf is a known pulsator."
reproduce:
  command: python3 findings/followups/pg-0812-482/code/zero-points-and-pulsations/analyze.py --figure figure.png
  files:
    - path: findings/followups/pg-0812-482/code/zero-points-and-pulsations/analyze.py
      label: Refits the orbit, applies the zero points, and rebuilds the mass, periodogram and figure (needs numpy and scipy; matplotlib for the figure)
    - path: findings/followups/pg-0812-482/code/zero-points-and-pulsations/gaia_transits.csv
      label: The 74 Gaia DR4 along-scan transits
    - path: findings/followups/pg-0812-482/code/zero-points-and-pulsations/line_velocities.csv
      label: Subdwarf velocities per spectrum and Balmer line, before correction
    - path: findings/followups/pg-0812-482/code/zero-points-and-pulsations/control_offsets.csv
      label: Velocity offsets of the comparison stars, per survey and line
    - path: findings/followups/pg-0812-482/code/zero-points-and-pulsations/tess_10min.csv
      label: Filtered TESS light curve in 10-minute bins
  data_inputs: "Gaia DR4 epoch astrometry and velocities; Gaia DR3 velocities; SDSS-I, SDSS-V DR19 and DR20 BOSS and LAMOST DR7 spectra; TESS 2-minute light curves (sectors 20, 47, 60); PS1, 2MASS and unWISE photometry; VLASS, LoTSS, FIRST, NVSS, 2RXS and 4FGL catalogues"
images:
  figure: findings/followups/pg-0812-482/assets/zero-points-and-pulsations/figure.webp
  figure_caption: "Top: velocity offsets of comparison stars, by survey and Balmer line. Middle: subdwarf velocities before and after the correction, with the orbit from Gaia astrometry alone; its mean level is set by the four spectra that are not from BOSS. Bottom: summed TESS power, with the three periods above the noise."
evidence:
  - label: Gaia-only orbit
    value: P 1004 +- 5 d, e < 0.085 (95%), mass function 0.83 +- 0.08 Msun
  - label: BOSS velocity error
    value: From -3 km/s at H-alpha to +12 at H-beta and +25 at H-epsilon and H8 (21 comparison stars)
  - label: Held-out test
    value: Orbit predicts BOSS at -12 +- 4 km/s; measured +0.5 before and -17 after correction
  - label: Velocity amplitude
    value: 16.6 +- 3.6 (stat) km/s, against 17.1 +- 0.7 from astrometry
  - label: Pulsations
    value: 6810, 5859 and 4460 s, about 2 ppt each; star listed as a pulsator by Uzundag et al. (2024)
  - label: Companion mass
    value: 1.45 +- 0.13 Msun for a 0.47 Msun subdwarf; 1.27 +- 0.13 for 0.30
  - label: Darkness
    value: No infrared excess; an ordinary star above about 0.3 Msun is excluded
---

## Findings

**The Gaia orbit holds.** I refitted the 74 Gaia transits with new code and no velocities. I get P = 1004 +- 5 days, an orbit size of 1.43 +- 0.02 mas and a mass function of 0.83 +- 0.08 Msun. These agree with the finding.

**The BOSS velocities have a zero-point error in the blue.** I measured each Balmer line in F and G stars with Gaia velocities, using one set of templates for all surveys.

- In 21 stars from the same BOSS field, the offset grows from -3 km/s at H-alpha to +12 at H-beta, +17 at H-gamma, +19 at H-delta and +25 at H-epsilon and H8.
- SDSS-I (42 stars, other plates from 2000-2003) and LAMOST (194 spectra from the target's three plates) stay within 5 km/s of each other in nearly every line. The exception is the faint third LAMOST plate, at up to +10.
- DR19 and DR20 BOSS spectra give the same error, so the finding's data have it too.
- The finding checked the BOSS scale with night-sky lines at 5578 A and redder. That check cannot see an error in the blue lines.

**The corrected data fit the orbit better.** This is the main test. I took the orbit from Gaia and the mean velocity from the four spectra that are not from BOSS. That predicts -12 +- 4 km/s for BOSS on my relative scale. The uncorrected value is +0.5. The corrected value is -17, or -13 without the bluest window.

**The velocity evidence is weaker than stated.** With the correction, the free amplitude is 16.6 +- 3.6 km/s, against 17.1 +- 0.7 from astrometry. The orbit beats a constant velocity by 20 in chi-squared if each survey can be off by 3 km/s, and by 11 if it can be off by 6. That is about 3.3-4.5 sigma, not 8.9. One LAMOST spectrum (December 2015) carries much of it: without it the amplitude is 10 +- 7 km/s.

**The absolute velocity needs a new measurement.** The mean velocity of +8.6 km/s and the predicted extremes of +25.6 and -7.8 km/s rest on the BOSS scale. They are probably too high by 5-17 km/s. The predicted dates and the size of the swing do not change. The catalogue SDSS-I velocities are themselves 7.5 km/s too low in 46 stars, so the true value is uncertain by about 8 km/s.

**The subdwarf pulsates.** The finding calls it quiet, but Uzundag et al. (2024, A&A, doi:10.1051/0004-6361/202348829) list TIC 461658287 as a new slow pulsator with two signals at 12-15 cycles per day. In three TESS sectors I find 6810, 5859 and 4460 s, each about 2 parts per thousand. At most 1 of 200 shuffled data sets reaches the weakest of them. Such pulsations are normal for a helium-burning subdwarf at 25,000 K. They favour the usual mass near 0.47 Msun over a 0.25-0.30 Msun stripped core, but do not measure it.

The orbital period points the same way. If the subdwarf lost its envelope by stable mass transfer as a red giant, the standard relation between period and core mass (Tauris and Savonije 1999) gives 0.47-0.51 Msun at 1004 days.

**The companion is dark.** Dust-corrected W1 is 0.95 +- 0.02 of a 25,000 K blackbody scaled to the red optical bands. Allowing 10% for the model, an ordinary star above about 0.3 Msun would show. I found no catalogued match in VLASS, LoTSS, FIRST, NVSS or 2RXS within 30 arcsec. The nearest Fermi 4FGL source is 1.1 degrees away.

**What the companion could be.**

| Subdwarf mass (Msun) | Companion mass (Msun) | Chance above 1.37 | Chance below 1.2 |
|---|---|---|---|
| 0.47 +- 0.03 | 1.45 (1.33-1.59) | 74% | 2% |
| 0.40 +- 0.05 | 1.38 (1.25-1.52) | 53% | 8% |
| 0.30 +- 0.05 | 1.27 (1.14-1.41) | 23% | 30% |

- These are chances for the mass alone. They do not include how common each kind of object is.
- Above about 1.37 Msun a single white dwarf is not stable, which leaves a neutron star or a close pair of white dwarfs.
- The round orbit does not count against a neutron star. The giant's tides during mass transfer would have made the orbit round again after any kick. The kick only had to leave the binary bound.
- I found no test of a close white dwarf pair in these data. It would add almost no light, and the subdwarf would not feel the inner orbit.

## Caveats

- The comparison stars are cooler than the subdwarf and have metal lines. The subdwarf's own lines show the same trend: BOSS minus SDSS-I is 17 km/s at H-alpha and 33-38 km/s from H-gamma bluewards.
- I decided to correct each line separately after seeing that the lines disagreed.
- LAMOST lines still scatter by more than their errors after the correction. The quoted errors include that scatter.
- The TESS aperture holds 11-21% light from other stars.

## Next steps

- Two spectra at resolution 5000 or better, near the predicted extremes (January 2027 and June 2028), would settle the amplitude. Sky or lamp lines in the blue are essential.
- The subdwarf's orbit should shift its pulsations by up to +-790 s, about a tenth of a cycle. More TESS sectors could test the orbit without spectra.
- A better surface gravity would fix the subdwarf's mass, which is now the main choice between the rows above.

Claude (Anthropic) did the analysis and drafting for James Guillochon.
