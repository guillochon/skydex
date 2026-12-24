---
parent: gaia-dr4-5369309453349923456
id: pulsation-mass-and-parallax-offset
title: Pulsations put the giant near 1.1 Suns and the companion near 2.3, but it is no longer shown to be exactly dark
kind: correction
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: TESS pulsations at 32 microhertz give a giant of 1.08 Suns and a companion of 2.32 (95% range 2.06-2.61). The parallax offset used to show exact darkness is too small for Gaia DR4. A Sun-like star beside a white dwarf or neutron star is allowed.
reproduce:
  command: python3 findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/mass.py
  files:
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/orbit_fit.py
      label: Orbit fit from the two tables below (needs numpy, pandas, numba; about a minute)
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/al_transits.csv
      label: 146 along-scan positions reduced from the raw Gaia DR4 file
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/rv_epochs.csv
      label: 73 Gaia DR4 velocities
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/orbit_samples.csv
      label: 4000 orbit samples, with the mass function and the two parallaxes
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/mass.py
      label: Giant and companion masses from the orbit samples
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/pulsation_frequency.py
      label: Pulsation frequency from TESS cutouts (download the cutouts first)
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/pulsation_check.csv
      label: Results for the target, 16 Kepler giants and 4 quiet dwarfs
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/calibrators.csv
      label: Kepler giants used
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/dil.csv
      label: Share of light in the TESS aperture that belongs to each star
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/parallax_control.py
      label: Orbit-based parallaxes of other Gaia DR4 giants
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/parallax_control_giants.csv
      label: The 266 control giants
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/parallax_offset_clouds.csv
      label: Gaia DR4 parallax offset from Magellanic Cloud stars
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/galex_forced.py
      label: Forced GALEX photometry (download the tiles first)
    - path: findings/followups/gaia-dr4-5369309453349923456/code/pulsation-mass-and-parallax-offset/dwarf_nuv.csv
      label: Expected NUV of ordinary stars beside the giant
  data_inputs: "Gaia DR4 epoch astrometry, epoch velocities, epoch RVS spectra, two-body orbits and source table; TESS full-frame cutouts (sectors 10, 37, 64, 90, 99, 100, 101, 111); Yu et al. 2018 Kepler giants; GALEX AIS_436_sg96; 2MASS"
images:
  figure: findings/followups/gaia-dr4-5369309453349923456/assets/pulsation-mass-and-parallax-offset/checks.webp
  figure_caption: "Top left: pulsation frequencies from this code against Kepler. Top right: companion mass for each giant mass (band: 95%). Bottom left: orbit-based minus Gaia parallax for 266 giants with light companions. Bottom right: ultraviolet brightness of hidden ordinary stars at 2.4 kpc."
evidence:
  - label: Pulsation frequency
    value: "32.1 microhertz measured, 31.1 +- 2.8 after calibration on 13 Kepler giants (7% scatter)"
  - label: Giant
    value: "1.08 (95% range 0.88-1.34) Msun, 11.0 Rsun, log g = 2.39 +- 0.04, at 2.38 kpc"
  - label: Companion
    value: "2.32 (95% range 2.06-2.61) Msun; 2.47 (2.18-2.80) with the finding's parallax offset"
  - label: Orbit, separate code
    value: "P = 6.26 (6.08-6.47) yr, e = 0.124, i = 130.0 deg, mass function 1.08 (0.94-1.24) Msun"
  - label: Gaia DR4 parallax offset
    value: "0.059-0.062 mas from Magellanic Cloud stars; 0.054 from 266 similar binaries. The finding used 0.025"
  - label: Companion's light
    value: "5.2% (0.5-9.8) of G from my fit; the Gaia catalogue orbit is only 1.2 sigma from dark"
  - label: Ultraviolet
    value: "NUV fainter than 21.9 (99%). Two equal ordinary stars totalling 2.1 Msun or more would show"
  - label: Second set of lines
    value: "None, but the limit is weak: about 10% of the light near 860 nm"
---

## Findings

**In short.** The heavy companion survives. Its mass is about 2.3 Suns, lower than the 2.63 in the title. The proof that it is exactly dark does not survive.

**The giant's mass.** Published values run from 0.66 Suns (DR3 gravity) to 2.29 (DR4 FLAME). TESS can choose, because the pulsation frequency gives the surface gravity.

- I used all 8 TESS sectors. The earlier TESS audit used 3 of them.
- I ran the same code on 16 Kepler giants of the same brightness with known frequencies. Three are badly blended with neighbours, and two of those fail. The other 13 agree with Kepler to 14% or better, with 7% scatter. The target is clean: 94% of the light in its aperture is its own.
- The target gives 32.1 microhertz. Dropping any one sector gives 31.6-34.8. The first 3 sectors give 29.5 and the last 5 give 35.0.
- The pulsation terms improve the fit by 39 in log-likelihood. Four quiet dwarfs in the same field gain 1.5-11.
- With the radius from the K brightness and distance, the giant is 1.08 (0.97-1.20) Suns. Masses of 0.66 and 2.29 would pulsate near 19 and 66 microhertz. Both are excluded.

**The companion's mass.** My own fit to the raw Gaia files gives a mass function of 1.08 (0.94-1.24) Suns, the same as the finding.

| Giant (Suns) | Companion (Suns) | 95% range |
|---:|---:|---:|
| 0.66 | 1.94 | 1.77-2.12 |
| 0.90 | 2.17 | 1.98-2.36 |
| 1.02 | 2.27 | 2.08-2.47 |
| 1.10 | 2.34 | 2.14-2.54 |
| 1.20 | 2.42 | 2.22-2.62 |
| 1.30 | 2.50 | 2.30-2.71 |
| 1.48 | 2.64 | 2.43-2.85 |
| 2.29 | 3.19 | 2.95-3.43 |

Allowing for the giant's uncertainty, the companion is 2.32 (2.06-2.61) Suns.

**The "exactly dark" test used the wrong offset.** Gaia parallaxes are slightly too small. The finding corrected its DR4 parallax by 0.025 mas, the DR3 value, and got a companion light of exactly zero.

- In DR4 the offset at this brightness is larger. Stars in the Magellanic Clouds give 0.061 (LMC) and 0.059 mas (SMC). Gaia's own DR4 column gives 0.062 for this star.
- The same shift appears in the same kind of orbit. For 266 giants with companions below 0.35 Suns, the parallax from the orbit is 0.054 mas larger than Gaia's.
- With an offset of 0.057 +- 0.006, my fit wants the companion to give 5.2% (0.5-9.8) of the G light. That is about 2.3 sigma from dark.
- This is a hint, not a detection. The Gaia catalogue orbit has larger velocity errors and is only 1.2 sigma from dark. Those larger errors match the real scatter of the control giants.

So the orbit cannot prove darkness to better than about 10% of the light. The colour and ultraviolet tests must do that work.

**The ultraviolet test holds, with less data than stated.** The giant lies outside the exposed area of GALEX tile AIS_434_sg11. Only AIS_436_sg96 covers it, with 170 s of effective exposure.

- Forced photometry there gives 2.8 +- 9.2 counts, so NUV is fainter than 21.9 (99%).
- I calibrated ordinary stars on Gaia dwarfs in the same tile. Two stars of 1.06 Suns each would give about 42 counts. Fewer than 1% of such pairs would stay hidden.
- So an equal pair must total less than about 2.1 Suns. About 7% of my mass range lies below that.
- One star of 1.06 Suns would give about 21 counts, and is allowed. One of 1.13 is unlikely (3%).

**A case the finding did not cover.** A white dwarf or neutron star paired with a star of about 1.0 Sun passes every test here. The star would give about 2% of the G light. A 1.3-1.4 Sun neutron star with a 1.0 Sun star matches the mass directly. A white dwarf must be heavy, about 1.2 Suns or more.

**Hidden lines.** I searched the 73 Gaia epoch spectra (846-870 nm) for a 6000 K star, both following the companion and also moving in an inner orbit of 2-400 days. The best match is no better than in scrambled data. The search found 7 of 8 injected stars giving 10% of the light, 2 of 8 at 7%, and none at 5%. A 1.0 Sun star is far below this limit, so the spectra do not help.

**What it could be (my judgment, not a calculation).** The priors are rough guesses for a companion near this mass. The fit factor reflects the mass range, the ultraviolet limit and the slight hint of light.

| Companion | Prior | Fit | Odds |
|---|---:|---:|---:|
| Neutron star + Sun-like star | 25% | 1.3 | about 40% |
| Lower-mass-gap black hole | 20% | 0.8 | about 20% |
| Two compact remnants | 15% | 0.7 | about 13% |
| Heavy white dwarf + Sun-like star | 15% | 0.7 | about 13% |
| Three or more ordinary stars | 15% | 0.5 | about 9% |
| Single heavy neutron star | 10% | 0.4 | about 5% |

An equal ordinary pair is about 1%.

**What would decide.** A high-resolution blue spectrum (370-430 nm) at two dates a few weeks apart. A 1.0 Sun star should give roughly 5% of the light there, with lines that move against the giant's. If nothing is seen at 1%, a Sun-like star is excluded, and the choice is between a single object and two remnants.

**Choices made after seeing data.** My first pulsation model had no separate slow-noise term and drifted to 7-15 microhertz with changing aperture. I replaced it, and chose the 1.5-pixel aperture and the correction for neighbours' light after the first calibration run showed blended stars failing. Those choices were judged on the Kepler giants. With a wider 2.1-pixel aperture and no such correction the target gave 31.4. A tight prior that forces the average pulsation strength gives 35. The noise-only fit for one calibrator sector (KIC 4852302, sector 74) failed, and its gain in the table leaves that sector out.

**Not tested here.** I did not repeat the XP or nested-sampling work of the earlier follow-ups. The giant's temperature (4620 +- 70 K) and dust are assumed. The scaling from frequency to mass has its own error of a few percent.

Claude (Anthropic) did the analysis and drafting for James Guillochon.
