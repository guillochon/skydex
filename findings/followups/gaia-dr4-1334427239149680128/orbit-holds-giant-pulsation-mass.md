---
parent: gaia-dr4-1334427239149680128
id: orbit-holds-giant-pulsation-mass
title: The orbit holds in a separate fit, and the giant's pulsations put it near 1.1 Suns
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: A new fit to all 93 usable Gaia transits gives a 17.8-year orbit and a dark companion of 2.80 (+0.23/-0.22) Suns. TESS pulsations at 5.2 microhertz, not 2.24, give a giant of 1.1 Suns. Ordinary star pairs remain excluded.
reproduce:
  command: python3 findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/orbit_fit.py
  files:
    - path: findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/orbit_fit.py
      label: Orbit fit from the two tables below (needs numpy, pandas and numba; takes a few minutes)
    - path: findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/al_transits.csv
      label: 93 along-scan positions reduced from the raw Gaia DR4 file; in_finding marks the 75 used before
    - path: findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/rv_epochs.csv
      label: 41 Gaia DR4 velocities
    - path: findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/pulsation_frequency.py
      label: Pulsation frequency from TESS cutouts (download the cutouts first)
    - path: findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/pulsation_check.csv
      label: Frequencies for the target and 16 Kepler giants
    - path: findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/control_giants.csv
      label: Single-star fits and velocity scatter for 14 nearby giants
    - path: findings/followups/gaia-dr4-1334427239149680128/code/orbit-holds-giant-pulsation-mass/nuv_controls.csv
      label: GALEX brightness of nearby giants
  data_inputs: "Gaia DR4 epoch astrometry, epoch velocities and epoch RVS spectra; TESS full-frame cutouts (sectors 25, 26, 52, 79); Yu et al. 2018 Kepler giants; GALEX AIS; Tycho-2; UCAC5; LAMOST DR8 velocity from the finding"
images:
  figure: findings/followups/gaia-dr4-1334427239149680128/assets/orbit-holds-giant-pulsation-mass/orbit_check.webp
  figure_caption: "Top left: velocities and the forecast from this fit. Top right: TESS brightness in sector 79. Bottom left: pulsation frequencies from this code against Kepler. Bottom right: companion mass, with the range open to a pair of ordinary stars."
evidence:
  - label: Orbit, separate code
    value: "P = 17.8 (16.2-20.1) yr, e = 0.27, K1 = 13.2 km/s, i = 82.8 deg"
  - label: Companion
    value: "2.80 Msun (95% range 2.36-3.28) for a giant of 1.15 +- 0.20 Msun"
  - label: Without LAMOST
    value: "2.77 Msun (2.32-3.26), P = 17.5 yr"
  - label: Data left out before
    value: "18 of the 93 transits that Gaia itself used"
  - label: Held-out test
    value: "Data before 2018.6 predict the next 27 transits and 14 velocities (chi2 21.0 and 12.3)"
  - label: Giant's pulsation
    value: "5.2 +- 0.7 microhertz after calibration on 16 Kepler giants; mass 1.12 (0.96-1.30) Msun"
  - label: Ultraviolet
    value: "Two equal ordinary stars totalling 2.26 Msun would be 1.35 mag too bright"
  - label: Second set of lines
    value: "None: 0.6 +- 0.7% of the light near 860 nm for narrow lines"
---

## Findings

**The orbit survives a separate analysis.** I reduced the raw Gaia DR4 epoch files again and fitted them with new code.

- The finding says no transits were dropped (75 of 75). The raw file has 93 distinct transits that Gaia's own solution used. The missing 18 include the two earliest, from October 2014.
- With all 93 transits, 41 velocities and the LAMOST point: P = 17.8 (+2.3/-1.7) years, e = 0.27, and a companion of 2.80 (+0.23/-0.22) Suns. The 95% range is 2.36-3.28.
- Without LAMOST: 2.77 Suns. Gaia alone predicts -40.4 (-41.3 to -39.6) km/s for the LAMOST date. LAMOST measured -39.4 +- 1.5.
- With the finding's 75 transits and its giant mass: 2.82 Suns, close to its 3.01.
- For a giant of 0.98 Suns the companion is 2.63 Suns. For 1.28 it is 2.89.

**Checks on the method.**

- I fitted only the data before 2018.6 and predicted the rest. The 27 later transits give chi2 = 21.0 and the 14 later velocities 12.3. A cutoff at 2018.0 also works (35 transits, 27.5; 17 velocities, 12.6). Smooth cubic curves miss the later positions by 0.4-0.9 mas, against 0.09 mas for the orbit.
- In six simulated systems with companions of 2.2-3.2 Suns, the fit was off by at most 0.3 Suns. The truth was always inside the 95% range.
- Twelve of 14 nearby giants of similar brightness and colour fit a single star, with scatter of 0.032-0.041 mas. The other two move, and look like binaries themselves. The target scatters by 0.64 mas as a single star and 0.042 mas after the orbit.

**Gaia's catalogue orbit is not a rival.** An orbit with its 14.9-year period fits only 3.4 worse in chi2, about 1.8 sigma. At that period my companion mass is still about 2.6 Suns. The catalogue's 2.05 Suns comes from a smaller velocity swing (12.0 km/s) and a giant of 0.98 Suns.

**The giant's mass.** The finding quotes a TESS peak at 2.24 microhertz as a match to the expected pulsation. That cannot be right. With this giant's size it would mean a mass of only 0.5 Suns.

- TESS shows cycles about 2 days long. The same code, run on 16 Kepler giants with known frequencies, reads 7% high with about 10% scatter. One of the 16 fails badly (3.7 instead of 6.8).
- The target reads 5.5 microhertz, or 5.2 +- 0.7 after calibration. A stricter cut on scattered light gave 6.2, or 5.8 calibrated.
- With a radius of 28.2 +- 0.7 Suns from the distance and K brightness, the mass is 1.12 (0.96-1.30) Suns. The stricter cut gives about 1.25. Gaia DR4's spectroscopic model gives 1.25 (1.17-1.30).
- This does not separate 0.98 from 1.28. It rules out a much lighter or much heavier giant. I used 1.15 +- 0.20.

**The companion still looks dark.**

- The giant's NUV brightness is normal. It is 0.2 mag brighter than the average for its colour, and the scatter among 204 nearby giants is 0.26 mag.
- I calibrated ordinary stars on nearby Gaia dwarfs seen by GALEX. Two stars of 1.00 Sun each would roughly match all the NUV light. Two of 1.13 would be 1.35 mag too bright. So an equal pair can total about 1.95 Suns, which agrees with the finding's 1.92. No orbit in my Gaia-plus-LAMOST sample goes that low.
- In 41 Gaia epoch spectra (846-870 nm) I searched for lines moving opposite to the giant. A 6000 K narrow-lined companion gives 0.6 +- 0.7% of the light. A 3% injected signal was recovered. A pair of 1.25-Sun stars should give roughly 2%, so this test is only marginal. Blurred lines are limited less well. The ultraviolet does the real work.
- One gap in the finding: a massive white dwarf (up to about 1.35 Suns) plus a star of up to 1.0 Sun also passes the ultraviolet test. That reaches 2.35 Suns. About 2% of my orbits are below that. A neutron star plus such a star is fully allowed, and so are three K dwarfs.

**Old positions do not help.** UCAC5 (2002) and Tycho-2 (1991) both agree with the orbit to about 2 sigma, using nearby stars to set the errors. They cannot test it, because the allowed orbits differ by only about 4 mas. The finding says the smaller Tycho-2 motion supports the orbit. It does not: the fit's long-term northward motion is 6.03 mas/yr, no closer to Tycho-2's 2.1 than Gaia DR3's 5.80. Tycho-2 scatters by 3 mas/yr for 131 quiet stars nearby.

**What it could be (my judgment, not a calculation).** Lower-mass-gap black hole about 40%. A close pair with at least one white dwarf or neutron star about 40%. Three or more faint ordinary stars about 10%. A single heavy neutron star about 7%. A problem with the data or model about 3%. I assume that black holes this light are rare, but that close pairs heavy enough are rare too. The mild eccentricity argues weakly against a strong supernova kick.

**Next step.** The forecast velocity is -57.1 (95% range -59.1 to -52.2) km/s at 2027.2 and -53.0 (-58.1 to -40.6) at 2029.2. The catalogue orbit gives -49.6 at 2027.2. One velocity a year through 2029 would fix the period. A high-resolution blue spectrum would test for a hidden G star beside a compact object.

**Not tested here.** I did not repeat the finding's LAMOST spectrum, XP or SDSS u-band work. The LAMOST velocity is taken from the finding.

Claude (Anthropic) did the analysis and drafting for James Guillochon.
