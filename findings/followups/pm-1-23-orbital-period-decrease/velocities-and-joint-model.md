---
parent: pm-1-23-orbital-period-decrease
id: velocities-and-joint-model
title: Archival VLT spectra show both stars of PM 1-23 moving, and favour a contact binary
kind: follow-up
author: James Guillochon (@guillochon), with Claude (Anthropic)
date: 2026-12-24
summary: Fifteen archival VLT spectra show the two stars moving in opposite directions. A joint fit with the light curve prefers a contact binary inside a wind, but not decisively. The masses stay uncertain, and the 0.6 solar masses I assumed earlier may be too low.
evidence:
  - label: Data
    value: 15 VLT/FORS2 1400V spectra (2016, 2023); folded ASAS-SN g and V and ZTF r light curves
  - label: Absorption star speed (O III 5592)
    value: 68 ± 6 km/s without two poor late-phase spectra; 60 to 94 in subsets
  - label: Wind star speed (broad He II emission)
    value: about 280 to 360 km/s by three measures; preliminary, wind lines may not follow the star
  - label: Control (interstellar 5780 band)
    value: 0.9 ± 3.2 km/s
  - label: Joint fit, chi-square (lower is better)
    value: contact 160; both stars just filling 206; oversized opaque wind 262
  - label: Masses if in contact
    value: about 2 to 11 and 0.8 to 2.8 solar masses, set by the wind star's uncertain speed
  - label: X-rays
    value: no match in seven catalogues (XMM, Chandra, ROSAT, eROSITA, Swift)
images:
  figure: findings/followups/pm-1-23-orbital-period-decrease/assets/velocities-and-joint-model/figure.png
  figure_caption: "Top: ASAS-SN g light curve with two models. Middle: what each model misses. Bottom: velocities. Solid lines are the absorption star, dashed lines the wind star. The contact curve is one of many that fit about equally well."
reproduce:
  command: python findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/fit.py fit
  data_inputs: "ESO archive FORS2 long-slit spectra (raw 2016 and 2023 April; ESO Phase 3 for 2023 September), ASAS-SN Sky Patrol V3 ID 46341494, ZTF light curves"
  files:
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/README.md
      label: Steps, model names and choices
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/velocities.csv
      label: Velocity of every spectrum
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/results.csv
      label: Best fit of every model
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/mass_profile.csv
      label: Which masses the contact model allows
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/variants.csv
      label: Contact against just-filling with changed assumptions
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/fit.py
      label: Joint fit
    - path: findings/followups/pm-1-23-orbital-period-decrease/code/velocities-and-joint-model/binary_model.py
      label: Binary model
---

## Findings

**Correction to my Harvard-plate follow-up.** I wrote that the masses are not measured, and assumed 0.6 solar masses for the hot star and 0.5 to 2 for the companion. I had missed a preliminary velocity curve from SALT: [Miszalski et al.](https://arxiv.org/abs/1507.07705) give a speed of 184 ± 8 km/s and warn that it may not trace the star. The spectra below suggest the heavier star could be well above 2 solar masses. The period decrease itself does not change.

**Both stars move.** I extracted 13 raw FORS2 spectra and added two that ESO had already reduced. Night-sky lines set the zero point of the raw ones.

- An O-type star shows narrow absorption. Its O III 5592 line moves by 68 ± 6 km/s either side of the mean.
- A second star shows broad helium emission from a fast wind. The emission moves the opposite way, by about 280 to 360 km/s depending on the line and method.
- An interstellar band stays still (0.9 ± 3.2 km/s).
- The wind star is in front at the deeper dip.

The wind star's speed is the weak point. Its line edges and centres disagree, and only one spectrum covers phases 0 to 0.4.

**A joint model prefers contact.** I fitted the light curves and velocities together with stars shaped by gravity, mutual heating, eclipses and a wind that absorbs light. Without wind, the model matches the PHOEBE code to 0.002 mag.

| Model, all with wind | Chi-square |
|---|---:|
| Contact | 160 |
| Both stars just filling their lobes | 206 |
| Only the absorption star filling its lobe | 209 |
| Round, opaque wind larger than the wind star | 262 |

The detached model does no better than the just-filling one. Contact also wins in all 17 variations of the assumptions, by 9 to 68 in chi-square.

**Why this is not proof.**

- The gap is small: contact misses the g light curve by 9.6 thousandths of a magnitude, against 10.9 for just-filling. Errors in the model could be that large.
- Without the spectral constraints, a detached pair with a small, faint absorption star fits as well (157 against 158). I reject it because that star would need a He II 4542 line of 3.9 Å. We observe 0.55 Å, and I expected about 0.75 Å before dilution. That expected value is my estimate, not taken from a published table.
- The two brightness peaks are unequal. I added a 2% sine term for this without a physical reason.
- I assumed the wind star is at least as hot as the absorption star. Without a wind and with that limit, no contact model fits.

**The masses are still loose.** In the contact model the tilt is about 53° and the lighter star has 0.22 to 0.47 of the heavier one's mass. The scale is not fixed. Anything from about 1.9 and 0.8 to 11 and 2.8 solar masses fits within 8 in chi-square of the best. Emission speeds of 280 km/s or more point to the upper end, and the SALT speed to about 3 and 1.2.

**What this means for the shrinking orbit.** For 3.4 and 1.2 solar masses, the measured rate needs about 6 millionths of a solar mass a year moving from the heavier to the lighter star, or 2.5 millionths leaving through the outer Lagrange point. For 9.5 and 2.6 it is 11 or 6 millionths. Both routes remain possible, and contact makes both easier.

**It may not be an ordinary planetary nebula.** The Gaia DR4 parallax is 0.054 ± 0.010 mas, so the system is probably beyond 8 kpc and very luminous. A massive or stripped-star binary is possible. I did not search for earlier proposals of this.

**X-rays.** I found no match in seven X-ray catalogues and no pointed observation. eROSITA lists other sources in this field down to about 3e-14 erg/s/cm². This argues against a bright accreting neutron star or black hole, unless it is heavily absorbed.

**Choices made after seeing the data.** I dropped two O III velocities after phase 0.84 from the joint fit, and chose the spectral constraints and the error floor. With all 15 spectra the O III speed is 71 ± 9 km/s.

**What would settle it.** Spectra at phases 0 to 0.4, then a wind-atmosphere model that gives the wind star's true speed and each star's share of the light. I did not measure the Gemini spectra from 2011 and 2012 or the bluer FORS2 spectra.

Claude (Anthropic) did the analysis and drafting. Based on data from the ESO Science Archive (including programme 096.D-0237), ASAS-SN, ZTF and Gaia.
