---
parent: gaia-dr4-1289291943235160448-dark-companion
id: gaia-refit-cfht-epochs
title: "Separate refit agrees on 3.8 solar masses; the star's true brightness decides whether it is a black hole"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "A new fit of the raw Gaia data gives 3.8 solar masses (68%: 3.0-5.1). Three unused CFHT images from 2021-2022 agree with the orbit but are too coarse to prove it. A single neutron star is likely only if the star is fainter and closer than it looks."
reproduce:
  command: cd findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs && python3 mass.py all
  files:
    - path: findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs/mass.py
      label: Companion mass and leave-out tests (run from its own folder; needs numba; about a minute per run)
    - path: findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs/masses.csv
      label: Mass from every run
    - path: findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs/controls_gaia.csv
      label: The same Gaia test on 24 comparison stars
    - path: findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs/simulations.csv
      label: Simulated orbits and the masses recovered from them
    - path: findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs/cfht_ties.py
      label: Position of the star on the CFHT images, tied to Gaia stars
    - path: findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs/cfht_target.csv
      label: CFHT positions with errors from control stars
    - path: findings/followups/gaia-dr4-1289291943235160448-dark-companion/code/gaia-refit-cfht-epochs/epoch_astrometry_raw.csv
      label: Gaia DR4 epoch astrometry as served by the archive
  data_inputs: "Gaia DR4 epoch astrometry and source table, Gaia DR3 nearby stars (ESA); CFHT MegaCam r images 2610276, 2610485, 2771840 (CADC); the finding's own ground table"
images:
  figure: findings/followups/gaia-dr4-1289291943235160448-dark-companion/assets/gaia-refit-cfht-epochs/orbit-mass-velocity.webp
  figure_caption: "Left: ground positions against the Gaia-only prediction. Middle: companion mass from each run. Right: expected velocity change, with 120 allowed orbits."
evidence:
  - label: Companion mass, separate code
    value: "3.8 solar masses (68%: 3.0-5.1; 97.5% above 2.4)"
  - label: One Gaia field of view predicting the other
    value: "chi-squared 475 to 63 and 591 to 54; no such gain in 24 comparison stars"
  - label: Simulated single neutron stars (1.4 and 2.0)
    value: "0 of 81 gave a lower limit as high as this star's"
  - label: Chance of 2.2 solar masses or less
    value: "1% as published; 9% if the star is like fast local dwarfs; 39% if it is 0.75 mag fainter"
  - label: New CFHT positions
    value: "6.7 +/- 3.8 mas south of straight-line motion; the Gaia orbit predicts 5.0"
---

## Findings

The orbit and the mass both hold up when I refit them with separate code. The orbit itself looks secure. Whether the companion is a black hole still depends on how far away the visible star is. No velocity exists yet, so this stays a candidate.

![Ground positions, companion mass and expected velocity change.](findings/followups/gaia-dr4-1289291943235160448-dark-companion/assets/gaia-refit-cfht-epochs/orbit-mass-velocity.webp)

### The Gaia orbit is real

I started from the raw Gaia DR4 epoch data and used my own reduction and a different sampler. My reduced positions match the finding's to better than 0.001 mas, so the comparison tests the fitting, not the input data.

- **Fit.** An orbit lowers χ² by 1,002 for 134 transits. A cubic curve lowers it by 882. For 24 comparison stars reduced the same way, the largest orbit gain is 23.
- **Cross-check.** An orbit fitted to one Gaia field of view predicts the other: χ² drops from 475 to 63 and from 591 to 54. None of the comparison stars shows a comparable gain.

### Companion mass

| Run | Median | 68% range | Chance of 2.2 or less |
|---|---|---|---|
| All data | 3.8 | 3.0–5.1 | 1% |
| Gaia alone | 3.8 | 3.0–5.0 | 1% |
| Scan-angle and colour terms left free | 4.4 | 3.3–6.1 | under 1% |
| One Gaia field of view / the other | 4.4 / 4.3 | 3.3–5.9 / 3.2–6.2 | 1% or less |
| Odd / even transits | 4.4 / 4.4 | 3.2–6.3 / 3.3–6.2 | 1% or less |
| Gaia errors raised by half | 4.3 | 3.2–5.9 | 1% |
| Without the 2018 periastron (2018.0–2018.45) | 4.8 | 3.5–7.3 | under 1% |
| Without the first year | 4.4 | 3.4–6.0 | under 1% |
| Without the last year | 3.2 | 2.3–4.6 | 12% |

Masses are in solar masses, with a prior flat in the logarithm of the mass. A flat mass prior raises the all-data median to about 4.2. Leave-out runs use Gaia only. The last year of Gaia data carries much of the lower limit.

### The star's brightness matters most

A fainter star would be closer, which makes the orbit and the companion smaller. I checked the finding's estimate (M_G = 5.56) against 7,931 nearby Gaia stars moved to the same colour.

| Assumed M_G | Median mass | Chance of 2.2 or less | Chance of 3 or less |
|---|---|---|---|
| 5.56, from the finding's spectrum | 3.8 | 1% | 18% |
| 5.65 ± 0.15, nearby stars of the same metallicity | 3.5 | 1% | 22% |
| 5.87 ± 0.25, fast-moving nearby stars | 3.0 | 9% | 49% |
| None; Gaia parallax only | 3.5 | 9% | 33% |
| 0.75 mag fainter than the finding | 2.3 | 39% | 84% |

Nearby stars support the finding's value if the star has near-solar metallicity. But this star moves fast across the sky, and the 90 nearby stars moving faster than 120 km/s are fainter (5.87) and metal-poor (median [M/H] about −0.55). The finding's Gaia spectrum disfavours that metallicity. A proper spectrum would settle it.

### What else could it be?

- **Single neutron star.** I simulated 81 orbits with companions of 1.4 or 2.0 through the real Gaia epochs. In 13 the median came out at 3.8 or more, so the median alone proves little. In none did the 97.5% lower limit reach 2.4, as it does here.
- **Two neutron stars (2.8 in total).** 5 of 41 simulations looked like this star. This remains a live alternative. So does a pair of massive white dwarfs near 2.4 in total, though that sits at the edge of the allowed range.
- **Ordinary stars.** Their light shrinks the motion Gaia sees. The best close pair of dwarfs gives an orbit about half the 97.5% lower limit on its size. A massive white dwarf plus a dwarf also falls short.

### New ground positions agree, but are not decisive

I made the Gaia-only prediction first. I then measured three CFHT r-band images from May 2021 and July 2022, which the finding does not list. Each was tied to 36–43 Gaia stars, with 21–24 control stars setting the errors.

- **CFHT.** The star sits 6.7 ± 3.8 mas south of straight-line motion on average. The orbit predicts 5.0. For the six values, χ² is 2.6 for the orbit and 6.1 for a straight line.
- **ZTF.** The finding's own ZTF seasons also fit the Gaia-only prediction better: χ² of 2.8 against 9.8 for 18 values.
- **Weight.** Together these mildly favour the orbit. They hardly change the mass, which rests on Gaia.

### Velocity test

I found no spectrum in SDSS DR18, DESI DR1, two LAMOST catalogues on VizieR (V/156 and V/164), or the Keck archive (HIRES, LRIS, ESI, DEIMOS, NIRSPEC). The Gemini archive needs a login and was not checked.

- **First:** one spectrum in early 2027 for metallicity, surface gravity and a starting velocity. This tests the mass at once, by fixing the star's brightness.
- **Then:** one velocity a year. From early 2027 the median expected change is 0.4 km/s after one year, 0.9 after two, 1.5 after three and 2.1 after four. The 68% range after four years is 0.5–10.
- **Next close approach:** about 2035, with a 17% chance before 2030 and 50% before 2035. The large velocity swing comes then.
- **A flat result is weak evidence.** Yearly spectra from 2027 to 2031 would show less than 1 km/s of change in 30% of the allowed orbits.

## Caveats

- An unknown Gaia fault in this star would affect every fit.
- All mass runs with a brightness estimate use the finding's value or my shift of it. I did not repeat its spectrum calibration.
- I chose the CFHT tie by the scatter of the control stars, not by the target. All 12 versions I tried put the star south of the line in the 2022 image, by 7–9 mas. The two 2021 images were taken a day apart and share errors.
- The first CFHT tie failed because it ignored the camera's distortion. I added that after seeing the control stars scatter by tens of mas.
- A February 2018 DECam image was too noisy (about 14 mas) because it was taken in g band at high airmass. A September 2026 CFHT image is still private.
- 12 of 203 simulations were dropped because the sampler had too few useful draws. The simulations assume that the star's brightness is known correctly.
- Upper mass limits are poorly fixed: they moved between 7 and 13 from one random seed to another. The lower limits are stable.
- Claude did the analysis and drafting under James Guillochon's direction.
