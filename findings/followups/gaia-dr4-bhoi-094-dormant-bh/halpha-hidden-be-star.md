---
parent: gaia-dr4-bhoi-094-dormant-bh
id: halpha-hidden-be-star
title: Hydrogen emission points to a hidden Be star, not a black hole
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-23
summary: The archival VLT spectrum shows broad H-alpha emission that the finding did not report, and ASAS-SN confirms the tidal signal. Both favour a light visible star with a hidden Be star over a black hole, but do not prove it.
reproduce:
  command: python3 findings/followups/gaia-dr4-bhoi-094-dormant-bh/code/halpha-hidden-be-star/analyze.py
  files:
    - path: findings/followups/gaia-dr4-bhoi-094-dormant-bh/code/halpha-hidden-be-star/analyze.py
      label: Rebuilds the H-alpha excess, half-period amplitudes, mass estimate and figure (needs numpy)
    - path: findings/followups/gaia-dr4-bhoi-094-dormant-bh/code/halpha-hidden-be-star/halpha_profiles.csv
      label: Normalised H-alpha profiles of the target and comparison stars, with model photospheres
    - path: findings/followups/gaia-dr4-bhoi-094-dormant-bh/code/halpha-hidden-be-star/photometry.csv
      label: ASAS-SN nightly relative photometry and Gaia DR4 epoch photometry
    - path: findings/followups/gaia-dr4-bhoi-094-dormant-bh/code/halpha-hidden-be-star/half_period_controls.csv
      label: Half-period amplitudes of the target and comparison stars
    - path: findings/followups/gaia-dr4-bhoi-094-dormant-bh/code/halpha-hidden-be-star/line_ew.csv
      label: Carbon, nitrogen and other line strengths against two normal A supergiants
  data_inputs: "ESO archive (GIRAFFE programme 112.25ES.001; UVES and FEROS spectra of bright A stars); Gaia DR4 epoch photometry, XP and RVS mean spectra; ASAS-SN Sky Patrol V3; Coelho (2014) model spectra from the SVO"
images:
  figure: findings/followups/gaia-dr4-bhoi-094-dormant-bh/assets/halpha-hidden-be-star/figure.webp
  figure_caption: "Left: H-alpha of BHOI-094 and of a normal A supergiant, each against a model photosphere. Middle: Gaia and ASAS-SN brightness folded on half the orbital period. Right: the same fit on comparison stars."
evidence:
  - label: H-alpha
    value: Extra light of 1.8-2.8 A equivalent width, about 400-600 km/s wide (VLT/GIRAFFE, 2023-12-09)
  - label: Same test on a normal star
    value: 0.4-1.1 A for HD 59612 (A6 Ib)
  - label: Tidal signal
    value: 2.5 +- 0.5 mmag in ASAS-SN g; largest of 19 comparison stars 1.4 mmag
  - label: Visible star's mass
    value: 2.5 (1.7-3.7) Msun from the tidal signal; about 5% chance above 4.8 Msun
  - label: Carbon
    value: C I lines present at near-normal strength, so the star is not deeply stripped
  - label: Reading
    value: Hidden Be star favoured, black hole not excluded; one epoch of H-alpha only
---

## Findings

**Hydrogen emission.** The GIRAFFE spectrum that gave the finding its independent velocity also covers H-alpha.

- The broad H-alpha absorption is partly filled in. Against model photospheres (7750-9000 K, log g 1.5-3.5) the extra light is 1.8-2.8 A in equivalent width and about 400-600 km/s wide.
- The profile is lopsided. At 60-120 km/s from the line centre the blue side is deeper (0.73 against 0.78). At 200-300 km/s the red side is deeper (0.81 against 0.86).
- The same method on the normal supergiant HD 59612 gives 0.4-1.1 A and a nearly symmetric line. Two more luminous supergiants (HD 80057, HD 111613) do show filled H-alpha, but with blue-shifted absorption from a wind. BHOI-094 does not have that shape.
- It is not light leaking from another star. The neighbouring fibre holds a star with H-alpha emission, but its whole emission peak is about 600 counts and the extra light here is about 1,400. The strong Be star Gaia DR4 5308891534243213568 is 21 fibres away.

**Why this favours a hidden Be star.** Be stars are fast-spinning B stars with a gas disk. The finding's impostor model has a 6-7 solar-mass B star giving about 10% of the light. A normal Be disk with an equivalent width of 18-28 A, diluted to 10%, gives what is seen. Strong Be stars are present in the same field: the star above has the parallax and proper motion of Ruprecht 79 and an H-alpha peak 6 times its continuum. Hidden Be stars explained the black-hole claims for [LB-1 and HR 6819](https://doi.org/10.1093/mnras/stab285).

A black hole would need its own glowing disk. The H-alpha power is about 1-2 x 10^33 erg/s, which is above the finding's X-ray limit of 1-2 x 10^32 erg/s. The visible star fills only about a quarter of its Roche lobe, so there is no obvious gas supply.

**The tidal signal is real.** The finding named this signal as the main support for the impostor and asked for a check.

- ASAS-SN g photometry (1,254 nightly averages, one per camera per night, 2018-2026) shows 2.5 +- 0.5 mmag at half the orbital period. None of 19 comparison stars exceeds 1.4 mmag. None of 368 other trial periods between 60 and 400 days gives as much.
- The part with maxima at the velocity extremes, as tides require, is 2.1 +- 0.5 mmag. The fitted maximum is 9 +- 3 days late, a mild mismatch.
- Gaia DR4 G gives 1.8 +- 0.5 mmag, with maxima within a day of the expected time. None of 55 field stars of similar brightness reaches that.
- With the star's brightness, temperature and orbit, the signal gives a visible star of 2.5 (1.7-3.7) solar masses, or 2.0 (1.3-3.1) if the companion gives 10% of the light. The 5.9 solar masses expected from the cluster age is disfavoured at about 95%. The companion is then about 7 solar masses.

**Carbon and nitrogen do not show deep stripping.** This is evidence against the simplest impostor.

- C I 6588, 7476 and 7861 A are detected at 25, 12 and 14 mA. Solar-composition LTE models at 8500 K give 41-48, 12-15 and 16-22 mA. A star stripped down to CNO-processed layers would have tens of times less carbon, and these lines would vanish.
- The N I lines are 3-14% stronger than in the normal A bright giant HD 147084, or up to about 25% after allowing for 10% dilution. That fits ordinary mixing in a giant.
- So the visible star kept part of its unprocessed envelope. That suits a donor of about 2.5 solar masses or more better than the 1.5-2 in the finding's best impostor model. I did not run evolution models to test this.

**Tests that did not decide anything.**

- Helium: the He I 6678 A signal at the expected companion velocity is 63 +- 35 mA. I added B and Be stars from the same field at 10% of the light. They change this by only 6-32 mA, so the missing helium line does not count against a hidden B star.
- Gravity from the Paschen lines runs from 1.7 to 3.5 in log g depending on how the continuum is set. I do not use it.
- Gaia XP spectrum: H-alpha is 1.5-2.0 A weaker than the trend of 36 similar stars, but those scatter by 1.1-1.4 A. This agrees with emission and proves nothing alone.
- Gaia RVS mean spectrum: no line outside the GIRAFFE result, and the narrow lines look shallower, perhaps because of orbital smearing. No emission is seen in the calcium lines.
- ESO holds no other spectrum of this star. The three GIRAFFE settings are all from one night.

## Limits

- H-alpha emission is seen at one epoch. The extra light is centred 7-52 km/s to the blue of the visible star, depending on model and method. The companion should be at about -60 to -70 and the centre of mass at -45. The sign is right for gas around the companion, but this does not measure its motion.
- The photospheric models are LTE. The comparison star has a lower gravity than BHOI-094.
- A low-mass visible star does not rule out a black hole by itself. It is the emission that tips the balance.
- My judgment, not a computed probability: about 80% hidden Be star, 12% black hole, 8% something else such as a triple.

## What would settle it

A few H-alpha spectra around the orbit. Emission that moves opposite to the visible star, with a speed near 15-25 km/s, would show gas around the companion. One blue spectrum would then show whether that companion has broad helium lines. If H-alpha is normal at other epochs, the case here weakens.

Analysis and drafting were done by Claude (Anthropic) for James Guillochon.
