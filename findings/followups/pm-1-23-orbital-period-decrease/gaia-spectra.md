---
parent: pm-1-23-orbital-period-decrease
id: gaia-spectra
title: Gaia DR4 spectra show the wind of PM 1-23 staying partly visible through its dips
kind: follow-up
author: James Guillochon (@guillochon), with Claude (Anthropic)
date: 2026-12-24
summary: In about 80 Gaia BP/RP visits the emission lines of PM 1-23 fade only about 40% as much as the star, so much of the line light comes from an extended wind. Stacking 39 noisy RVS spectra gives a hint, not a detection, of the wind star moving at about 280 km/s.
evidence:
  - label: Data
    value: 84 BP/RP and 39 RVS single-visit spectra from Gaia DR4 (81 BP and 79 RP usable)
  - label: He II 4686 + C III 4650 response
    value: 0.61 ± 0.11 (1 = constant line light, 0 = dims like the star); none of 300 scrambled sets as strong
  - label: H-alpha response
    value: 0.62 ± 0.22; 2 of 300 scrambled sets as strong
  - label: Injected fake lines
    value: ratios of 0, 0.5, 1 and 1.5 come back within 0.1
  - label: RVS stacking
    value: best speed 280 to 380 km/s in the wind star's direction; matched by 0.5 to 1% of scrambles at the same speed, 1 to 5.5% at any speed
  - label: Joint model with 5 to 10% steady light
    value: contact 159 to 165 in chi-square; both stars just filling 214 to 222
images:
  figure: findings/followups/pm-1-23-orbital-period-decrease/assets/gaia-spectra/figure.png
  figure_caption: "Change in the shape of the Gaia BP (top) and RP (bottom) spectrum when the star is 30% fainter. The bumps are emission lines standing out more. Bands are 1-sigma errors."
reproduce:
  command: python findings/followups/pm-1-23-orbital-period-decrease/code/gaia-spectra/lines.py
  data_inputs: "Gaia DR4 DataLink EPOCH_SPECTRUM_XP and EPOCH_SPECTRUM_RVS for 3049278041153797760 (run fetch.py first); folded ASAS-SN g and ZTF r light curves from the velocities-and-joint-model follow-up"
  files:
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/gaia-spectra/README.md
      label: Steps and definitions
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/gaia-spectra/line_response.csv
      label: Line response, controls and injections
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/gaia-spectra/lines.py
      label: BP/RP line measurement
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/gaia-spectra/rvs_stack.py
      label: RVS stacking and scrambles
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/gaia-spectra/rvs_scan_120.csv
      label: Stacking strength at each trial speed
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/gaia-spectra/steady_light.csv
      label: Joint fit with steady light
---

## Findings

**The emission lines stand out more when the star dims.** Gaia took a coarse blue and red spectrum at each of 84 visits. I divided each by its total and asked how the shape changes with the star's brightness around the 1.2628-day orbit. The two strongest changes fall on known emission lines: the He II 4686 and C III 4650 blend, and H-alpha. A third bump near 580 nm is where other carbon and helium lines sit.

| Feature | Response | Deeper-dip half | Shallower-dip half |
|---|---:|---:|---:|
| He II 4686 + C III 4650 | 0.61 ± 0.11 | 0.55 ± 0.11 | 0.93 ± 0.29 |
| H-alpha | 0.62 ± 0.22 | 0.59 ± 0.23 | 0.88 ± 0.60 |

A response of 1 means the line light stays constant while the star dims. A response of 0 means the line dims by the same fraction as the star. The lines fade about 40% as much as the star. So part of the line light comes from gas that the dips do not hide, probably an extended wind. The two halves of the orbit do not differ significantly.

**Checks.** In 300 sets with scrambled phases, none gives as strong a change for the helium and carbon blend, and two do for H-alpha. Fake lines added at known strengths come back within 0.1. The brightness comes from ASAS-SN and ZTF, not from the Gaia spectra themselves.

**Contact is still preferred.** My [joint model](https://github.com/macrogrants/skydex/blob/main/findings/followups/pm-1-23-orbital-period-decrease/velocities-and-joint-model.md) left out this steady light. With 5 to 10% added, contact gives chi-square 159 to 165 and both stars just filling their lobes gives 214 to 222. Without it they were 160 to 162 and 206. The other weak points of that model remain, so contact is still not proven.

**A hint of the wind star's motion.** Gaia's sharper RVS spectra cover 846 to 870 nm. Each of the 39 has a signal-to-noise of only about 2, and none has a valid Gaia velocity. But 21 fall at phases 0 to 0.4, where the VLT data have one spectrum. I shifted them for a range of trial speeds and stacked them.

- The stack is strongest for motion in the wind star's direction, at 280 km/s for two assumed line widths and 380 km/s for a narrower one. The emission in the VLT spectra moves at about 280 to 360 km/s.
- For the two wider line widths the best orbital phase matches the VLT one with no shift. For the narrow one it is off by 0.05.
- The strongest emission is near 8669 Å, close to Paschen 13 (8667 Å in vacuum).
- Of 200 scrambled sets, 0.5 to 1% are as strong at the same speed, and 1 to 5.5% at any speed. I tried three line widths, which weakens this further.
- The peak is broad, and the 12 visits at phases 0.5 to 1 do not show it on their own.

I count this as a hint. It is not a velocity measurement.

**Caveats.**
- The BP/RP spectra are too coarse to separate nearby lines or measure velocities.
- The responses depend on average line strengths from VLT spectra. For H-alpha that is two exposures, both near phase 0.3.
- The VLT spectra alone give a weaker and uncertain response for the blend, about 0.3 ± 0.4.
- I chose the fit windows after seeing the average spectrum. An earlier version with a fixed, wider line gave larger changes, but its negative side lobes showed it was not clean, so I replaced it.

**What would help.** Better spectra at phases 0 to 0.4 remain the most useful next step. They would test the wind star's speed directly, and with it the masses.

Claude (Anthropic) did the analysis and drafting. This work uses data from ESA's Gaia mission processed by DPAC, the ESO Science Archive, ASAS-SN and ZTF.
