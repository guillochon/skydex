---
parent: gaia-dr4-ns-6729036970456625408
id: velocity-stack-parallax-bias
title: 32 Gaia spectra do not settle the orbit, and Gaia's parallax bias lowers the companion to about 1.6 Suns
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: A stack of 32 faint Gaia RVS spectra neither confirms nor excludes the predicted velocity swing. A separate orbit fit gives 1.83 Suns, or 1.57 (1.40-1.78) once Gaia's listed parallax bias is removed. A neutron star is still favoured, less firmly.
reproduce:
  command: python3 findings/followups/gaia-dr4-ns-6729036970456625408/code/velocity-stack-parallax-bias/orbit_fit.py all
  files:
    - path: findings/followups/gaia-dr4-ns-6729036970456625408/code/velocity-stack-parallax-bias/orbit_fit.py
      label: Orbit fit from the table below (numpy, pandas, numba; under a minute per run)
    - path: findings/followups/gaia-dr4-ns-6729036970456625408/code/velocity-stack-parallax-bias/al_transits.csv
      label: 71 along-scan positions reduced from the raw Gaia DR4 file
    - path: findings/followups/gaia-dr4-ns-6729036970456625408/code/velocity-stack-parallax-bias/rvs_stack.py
      label: Velocity stack (download the two Gaia epoch-spectrum files named inside first)
    - path: findings/followups/gaia-dr4-ns-6729036970456625408/code/velocity-stack-parallax-bias/velocity_controls.csv
      label: Scores for 92 constant stars, and for the same stars with an orbit added
    - path: findings/followups/gaia-dr4-ns-6729036970456625408/code/velocity-stack-parallax-bias/known_binaries.csv
      label: Measured against predicted swing for 23 Gaia astrometric binaries
    - path: findings/followups/gaia-dr4-ns-6729036970456625408/code/velocity-stack-parallax-bias/fake_orbits.csv
      label: Fitted masses for 267 simulated orbits with known companions
  data_inputs: "Gaia DR4 epoch astrometry, epoch RVS spectra, gaia_source and nss_two_body_orbit; GALEX AIS near-ultraviolet tile AIS_370_sg64"
images:
  figure: findings/followups/gaia-dr4-ns-6729036970456625408/assets/velocity-stack-parallax-bias/checks.webp
  figure_caption: "Left: size of the measured velocity swing against the one predicted from the sky orbit (either sign), for 23 known binaries and this star. Middle: velocity score for 92 constant stars, the same stars with an orbit added, and this star. Right: companion mass before and after removing Gaia's listed parallax bias."
evidence:
  - label: Velocity data
    value: "32 Gaia RVS epoch spectra, combined S/N about 4; Gaia lists no single-epoch velocities"
  - label: Predicted swing, positions only
    value: "K1 = 17 km/s (68% 10-22, 95% 4-29)"
  - label: Orbit against constant velocity
    value: "Likelihood ratio 0.4 after calibration; 9% of stars with an added orbit score as low"
  - label: Method check
    value: "23 known binaries: measured/predicted swing 1.17 +- 0.07"
  - label: Companion, published parallax
    value: "1.83 (1.64-2.06) Msun, P(>1.38) = 99.7%"
  - label: Companion, bias removed
    value: "1.57 (1.40-1.78) Msun, P(>1.38) = 87%"
  - label: Fakes with a true 1.30 Msun companion
    value: "4 of 67 fit at 1.57 or more, 1 of 67 at 1.83 or more"
  - label: Near-ultraviolet
    value: "0.86 +- 0.09 counts/s against a median 1.04 for 47 similar stars: no excess"
---

## Findings

**Gaia's own spectra test the orbit, but weakly.** DR4 serves 32 RVS epoch spectra of this star. They are too faint for single velocities, and Gaia lists none. I combined them instead.

- I first fitted the orbit from positions alone and saved the predicted velocities. Then I shifted the spectra along those curves and compared the match with a constant velocity. Positions cannot give the sign of the motion, so both signs are allowed.
- The settings were chosen on control stars before I scored this star.
- The method works. For 23 nearby Gaia binaries (G = 13.7-14.8) the measured swing is 1.17 +- 0.07 times the predicted one. Allowing either sign pushes this ratio up a little, because noise then always counts as motion.
- This star shows no clear motion. Its swing is 0.4 +- 0.4 of the central prediction. The formal error is too small: constant stars scatter by 0.9.
- 80% of 92 constant stars score at least as high as this star. When a predicted orbit is added to those same stars, 9% score as low. The likelihood ratio is 0.4, a mild lean toward no motion or a small swing.
- With this orbit's shape, a swing of 18.2 km/s would score this low 6.5% of the time, 25 km/s 2%, and 10 km/s 20%.

**A small swing would not remove the heavy companion.** The mass comes from the size of the orbit on the sky and the parallax. The swing also depends on the tilt, which is poorly known: 31 (19-39) degrees. The finding's 18.2 km/s is therefore not a sharp prediction. The positions allow 4-29 km/s at 95%.

**The orbit holds in a separate fit.** For all 71 used transits: P = 246.8 +- 1.0 days, e = 0.38 +- 0.10, and a companion of 1.83 (1.64-2.06) Suns for a star of 1.12 +- 0.08 Suns.

- Each field of view alone gives 1.83 and 1.99 Suns. Even and odd transits give 1.80 and 2.19. The first half gives 1.73.
- The second half gives 3.1 Suns. That looks alarming but is normal: 4 of 15 simulated orbits with a true 1.83 did the same or worse. Half the data fits heavy.

**The parallax matters more than the finding allows.** The finding adds 0.025 mas. Gaia DR4 lists a bias of -0.056 mas for this star.

- I checked the sign and size on 793 quasars, whose true parallax is zero. They average -0.049 +- 0.004 mas, and the bias column says -0.051 for them.
- Removing the bias gives 1.61 Suns. A larger parallax also means a fainter star, so I lowered its mass to 1.05 Suns. The companion is then 1.57 (1.40-1.78) Suns, with an 87% chance of being above 1.38. The finding quotes 96-98%.

**Could it be a white dwarf?** I made fake orbits with a true companion of 1.30 Suns. Of 67, 4 fitted at 1.57 or more and 1 at 1.83 or more. A heavy white dwarf is unlikely from the orbit alone, but not excluded.

**No hot white dwarf shows.** On the GALEX tile the star is no brighter in the near-ultraviolet than 47 field stars of the same colour. An extra 0.4 counts/s would need a white dwarf hotter than roughly 32,000 K at 1.0 Sun or 60,000 K at 1.3 Suns (blackbody estimate). Cooler ones stay hidden.

**A birth kick is not needed.** Sudden loss of about 1.1 Suns in a circular orbit gives this eccentricity and moves the system by only about 8 km/s. The 50 km/s in the finding is also ordinary for an old disk star. Neither one identifies a neutron star.

**My reading (judgment, not a calculation).** Neutron star about 70%, one massive white dwarf about 15%, a close pair of white dwarfs about 10%, something else about 5%.

**What would settle it.** A few spectra with errors under 2 km/s, near the two extremes of the orbit, would fix the tilt and test the orbit. They would not change the mass much. The mass needs a better parallax and a better mass for the visible star.

**Not checked.** TESS light curves, X-rays and radio. I took the case against two ordinary stars from the finding and the earlier scorecard. No ground-based spectrum turned up in the ESO archive, GALAH DR3 or RAVE DR6.

Analysis and drafting by Claude (Anthropic) for James Guillochon.
