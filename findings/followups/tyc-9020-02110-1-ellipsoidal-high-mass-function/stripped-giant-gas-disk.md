---
parent: tyc-9020-02110-1-ellipsoidal-high-mass-function
id: stripped-giant-gas-disk
title: A gas disk and a very light giant point to a stripped star, not a black hole
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: Gaia epoch spectra show double-peaked calcium emission from gas around the companion, and the tides give a giant of only about 0.6 Suns. Both favour a stripped giant with a hidden B star over a black hole, but do not prove it.
reproduce:
  command: python3 findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/analyze.py
  files:
    - path: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/analyze.py
      label: Rebuilds the spectral separation, tidal amplitudes, giant mass and figure (needs numpy and scipy; matplotlib for the figure)
    - path: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/rvs_epoch_flux.csv
      label: The 24 Gaia DR4 epoch spectra (time in BJD - 2455197.5)
    - path: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/rvs_epoch_error.csv
      label: Errors of the epoch spectra
    - path: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/caii_profiles.csv
      label: Separated Ca II profiles of the target and ten comparison binaries
    - path: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/halpha_controls.csv
      label: H-alpha strengths of the target, normal F giants and comparison binaries
    - path: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/asassn_nightly.csv
      label: ASAS-SN relative photometry, one point per camera per night
    - path: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/code/stripped-giant-gas-disk/tess_qlp_sap.csv
      label: TESS QLP raw-flux light curve in 6-hour bins
  data_inputs: "Gaia DR4 epoch and mean RVS spectra, XP spectra, ESP-ELS H-alpha and SB1 orbits; ASAS-SN Sky Patrol; TESS QLP; SkyMapper, 2MASS and AllWISE photometry; Coelho and Kurucz model spectra from the SVO"
images:
  figure: findings/followups/tyc-9020-02110-1-ellipsoidal-high-mass-function/assets/stripped-giant-gas-disk/figure.webp
  figure_caption: "Top left: light that does not follow the giant, around the Ca II lines. Top right: H-alpha strength against that expected for the star's temperature. Bottom left: ASAS-SN brightness folded on the orbit. Bottom right: predicted tidal signal against the giant's mass."
evidence:
  - label: Ca II emission
    value: Double-peaked at -119 and +132 km/s in all three lines, 0.83 +- 0.10 A per line, not moving with the giant
  - label: Same test on ten binaries
    value: Emission in 3, none in 7; the same 3 have weak H-alpha
  - label: H-alpha
    value: -0.01 +- 0.01 nm of absorption; 39 normal F giants give 0.11-0.25 nm
  - label: Tidal signal
    value: 19.3 +- 0.5 mmag in ASAS-SN g; 24 comparison stars all below 0.9 mmag
  - label: Giant's mass
    value: 0.6 (0.4-0.9) Msun with 15% hidden light; 0.9 (0.6-1.2) with none
  - label: Companion's mass
    value: 4.8 (4.4-5.3) Msun, so a single B star is possible again
  - label: Reading
    value: Stripped giant with a hidden B star and gas disk favoured; black hole not excluded
---

## Findings

**There is gas around the companion.** Gaia DR4 released all 24 epoch spectra of this star (8460-8700 A). I split them into one spectrum that moves with the giant and one that moves the opposite way, more slowly.

- The second spectrum has double-peaked emission at all three Ca II lines, with peaks at -119 +- 4 and +132 +- 4 km/s. That is the normal sign of a rotating disk.
- Six simulated data sets with no second light do not produce it.
- The split also returns the interstellar band at 8620 A, which should not move with the giant. That is a useful check.
- For a companion of about 5 solar masses, 125 km/s puts the outer disk near 48 solar radii. The giant's tides should cut a disk off at 47-49 solar radii.

I ran the same code on ten other Gaia binaries with evolved F or A stars and similar velocities. Three show the same emission and seven do not. The three with emission all have weak H-alpha in Gaia's separate low-resolution spectra. The seven without it have normal H-alpha. So the signal is not a general flaw of the method. The three (Gaia DR4 2163472539934250496, 5780828175702576384 and 6382036220324053376) look like systems of the same kind and deserve their own study.

**H-alpha is filled in.** Gaia's own catalogue gives -0.014 +- 0.011 nm of absorption, against 0.19 nm expected. The weakest of 39 normal F giants is 0.108 nm. About 2 A of emission is needed to fill the line.

**The giant is far too light to be normal.**

- ASAS-SN (2,146 camera-nights, 2016-2026) confirms the tidal signal at 19.3 +- 0.5 mmag in g and 18.0 +- 1.1 in V, locked to the orbit. Other trial periods give at most 5.5 mmag.
- Raw TESS fluxes give 15 mmag, but 8 mmag if slow drifts within sectors are ignored. TESS confirms the signal, not its exact size.
- The size and temperature of the giant follow from its brightness and distance: about 12-13 solar radii at 7,000 K. With the finding's 16 mmag in Gaia G, the giant's mass is 0.61 solar masses (68% range 0.43-0.87) for 15% hidden light. With no hidden light it is 0.88 (0.64-1.22).
- The catalogue mass of 2.9 predicts only about 3-4 mmag. The chance that the giant exceeds 2 solar masses is below 1%.
- The motion of the disk emission gives a rough second check. The companion moves at 0.20 of the giant's speed, which is the mass ratio, and implies a giant of about 1 solar mass. Injected signals are recovered to +- 0.02, but leaving out pairs of spectra gives +- 0.12, and one half of the data alone gives no useful value. I treat this only as support.

A star this light and this bright (about 300 Suns) has lost most of its envelope to its companion.

**The companion can be one ordinary B star.** The finding excluded a single star of 5.3-7.3 solar masses, using a 2.9 solar-mass giant. With the lighter giant the companion is 4.8 (4.4-5.3) solar masses.

- I fitted the Gaia spectrum plus JHK and WISE with a giant and a main-sequence companion at the known distance. No companion light fits worst (chi-square 278 for 131 points). One 4-solar-mass star gives 164, one of 4.5 gives 218 and one of 5 gives 271. Pairs give 157-182. They supply 13-22% of the light, as the astrometry needs. So a single star fits best near the light end of the 4.4-5.3 range.
- This is not proof by itself. The fit also adds at least 10% of hot light to 8 of 33 normal giants, so model errors matter.
- For one 4.5 solar-mass star I predict a tidal BP/RP ratio of 1.03-1.10. The measured 1.12 +- 0.07 agrees.

**Why not a black hole.** A black hole could also hold a disk. But the giant fills only about 55% of its Roche lobe, so it is not feeding one now. The 13-22% of extra light would need another source of a few hundred Suns, and the finding reports no X-rays. A B star explains the light, the mass and the disk together. [LB-1](https://doi.org/10.1051/0004-6361/202038275), [HR 6819](https://doi.org/10.1051/0004-6361/202038682) and [V723 Mon](https://doi.org/10.1093/mnras/stac815) also turned out to be stripped stars with normal companions.

**Tests that did not decide anything.**

- Nitrogen: the N I lines at 8683 and 8686 A are about 3 times stronger than in standard models, but normal luminous F giants show nearly the same. The star is at the top of their range. This fits stripping without proving it.
- Hidden close pair: TESS shows no eclipses at periods of 0.6-12 days. Injected eclipses 0.4% deep were found 6 times out of 6, and 0.2% deep 4 of 6. An orbit tilted like the outer one would not eclipse, so a pair is still possible.
- TESS has a weak signal near 0.374 days (0.2-1.1 parts per thousand) in all eight sectors. Its period and strength drift, as in fast-spinning B stars. It could also come from a neighbour in the large TESS pixels.
- Broad lines of the B star: the 24 spectra are too noisy and too red to show them.
- ESO's archive holds no spectrum of this star, only VVVX images. I found no GALEX, XMM or Swift ultraviolet detection.

## Limits

- The mass rests on the distance, the extinction and standard tidal theory. More hidden light makes the giant lighter still.
- The Ca II strength depends a little on how the second spectrum is smoothed. The binaries without emission come out slightly negative, so the true emission may be stronger.
- I chose the Ca II test after seeing the first separated spectrum. The ten comparison binaries were then chosen by velocity, brightness, temperature, gravity and number of spectra, before looking at their Ca II lines.
- My judgment, not a computed probability: about 75% stripped giant with one B star, 13% stripped giant with a close pair, 7% black hole, 5% something else.

## What would settle it

One high-resolution blue spectrum (3900-5000 A) when the giant moves fastest, for example near 2026-12-28 or 2027-01-23. A B star giving about a quarter of the blue light should show broad He I 4026 and 4471 A lines, shifted away from the giant's sharp lines. If they are missing at the 5% level, the black hole is back in play.

Analysis and drafting were done by Claude (Anthropic) for James Guillochon.
