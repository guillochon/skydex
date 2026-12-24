---
parent: izanamisia-probable-isolated-black-hole-gaia-dr4
id: neighbour-test-galactic-mass-imaging
title: "Izanamisia stays a black hole: a neighbour star can hardly fake it, and where to look in 2027-2030"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "A Galactic-model fit gives 5.8 (+1.2/-0.9) solar masses at 1.4 kpc. The faint neighbour proposed as a loophole does not work at Gaia's resolution; one that does must hold 11-34% of the light within 45 mas, and still leaves a lens near 4 solar masses."
reproduce:
  command: python findings/followups/izanamisia-probable-isolated-black-hole-gaia-dr4/code/neighbour-test-galactic-mass-imaging/scan.py
  files:
    - path: findings/followups/izanamisia-probable-isolated-black-hole-gaia-dr4/code/neighbour-test-galactic-mass-imaging/model.py
      label: Joint light-curve and along-scan model, with the line-spread neighbour term
    - path: findings/followups/izanamisia-probable-isolated-black-hole-gaia-dr4/code/neighbour-test-galactic-mass-imaging/profile.py
      label: Mass profiles and neighbour map
    - path: findings/followups/izanamisia-probable-isolated-black-hole-gaia-dr4/code/neighbour-test-galactic-mass-imaging/nest.py
      label: Nested sampling by lens-mass window, two seeds
    - path: findings/followups/izanamisia-probable-isolated-black-hole-gaia-dr4/code/neighbour-test-galactic-mass-imaging/galactic.py
      label: Galactic density, kinematics, event-rate and remnant mass priors
    - path: findings/followups/izanamisia-probable-isolated-black-hole-gaia-dr4/code/neighbour-test-galactic-mass-imaging/results.json
      label: Derived numbers quoted here
  data_inputs: "Gaia DR4 epoch astrometry and photometry, Gaia DR3/DR4 field stars, NEOWISE single exposures, Pan-STARRS DR2"
images:
  figure: findings/followups/izanamisia-probable-isolated-black-hole-gaia-dr4/assets/neighbour-test-galactic-mass-imaging/figure.webp
  figure_caption: "Left: cost of each lens mass. Middle: cost of the rival u0 > 0 solution when its extra shift comes from a real star, using Gaia's line-spread bias; crosses mark the neighbours suggested in the finding. Right: predicted lens positions, and the small area where a mimicking neighbour would have to sit."
evidence:
  - label: Lens mass with Galactic prior
    value: "5.8 (+1.2/-0.9) solar masses; 5.4 (+0.9/-0.7) with a flat prior"
  - label: Distance and speed
    value: "lens at 1.4 (+0.3/-0.3) kpc, 125 +/- 25 km/s from local disc rotation on the sky"
  - label: Neighbour loophole
    value: "3% of light at 0.17 arcsec costs delta chi2 = 42-74, 6% at 0.09 arcsec costs 18-47; needs 11-34% of light at 14-43 mas"
  - label: Mass if a neighbour is there
    value: "4.1 (+0.8/-0.6) solar masses; 2.5 costs delta chi2 = 12-16"
  - label: New infrared detection
    value: "NEOWISE W1 on 2016-09-22: 1.45 +/- 0.05 times baseline (model 1.54), delta chi2 = 55 over no event"
  - label: Imaging target
    value: "lens 176 +/- 15 mas from the source in mid-2027 and 225 +/- 18 mas in mid-2030, position angle 269 +/- 5 deg"
---

## What this adds

The finding, Kaczmarek et al. (arXiv:2612.06217) and the DPAC paper (arXiv:2612.04044) already show a dark, heavy lens. The finding left one loophole. A shift that follows the brightness, for example from a faint neighbour star, lets the u0 > 0 solution fit, with a mass near 3.2 solar masses. This follow-up tests that loophole with a real star, adds a Galactic model with stellar motions, and predicts what imaging should see.

I refitted the raw Gaia DR4 epochs (99 G transits, 94 along-scan transits) with new code. The preferred solution comes out as before: thetaE = 4.85 mas, heliocentric tE = 108.5 d, piE = 0.113, M = 5.3 solar masses (best fit), and u0 < 0 favoured by delta chi2 = 86.

## A faint neighbour cannot do it

- The finding treats a neighbour's pull as separation times light fraction. Gaia's image is only about 0.1 arcsec wide along the scan, so the pull of a star further out fades. I used the Lindegren et al. (2022) bias formula, as coded in `gaiamock`, with 90 mas resolution, and repeated the test at 60 and 120 mas.
- The neighbours suggested in the finding fail. A star with 3% of the light at 0.17 arcsec costs delta chi2 = 74 (42-74 for the three resolutions), and 6% at 0.09 arcsec costs 21 (18-47).
- A neighbour works only with 11-34% of the light at 14-43 mas and position angle 158-185 deg (95% ranges). That is G of about 19.7-20.9.
- Such a star also changes the light curve, which raises the lens mass. The best mass is then 4.1 (+0.8/-0.6) solar masses, not 3.2, and 2.5 solar masses costs delta chi2 = 12-16.
- An unrelated star of that brightness within 40 mas has a chance of about 2 in 100,000 from Gaia counts in the field. A bound companion is more likely. If 15% of such sources have a companion at 10-300 mas, the neighbour solution has odds of about 2 in a million (1.5 in 10,000 if the astrometric tails are widened by the finding's factor of 1.32).
- The remaining loophole is a shift with no star behind it, such as an instrument effect. Using the finding's rate of such shifts (about 1 in 10), I get odds of 0.0003-0.005, in line with its estimate. With the Galactic prior the lens is then 3.9 (+0.7/-0.5) solar masses.

## Mass, distance and lens type

- Priors: thin disc, thick disc and halo densities and velocities; lensing-rate weighting; and white dwarf, neutron star and black hole numbers of 10%, 0.8% and 0.15% of stars, with kicks of 0, 200 and 80 km/s per axis. The model's mean motion at 1.4 kpc (-4.9, -0.9 mas/yr in l, b) agrees with field stars at 1-2 kpc (-4.4, -1.1).
- Result: M = 5.8 (+1.2/-0.9) solar masses and lens distance 1.4 +/- 0.3 kpc. A log-flat black hole mass prior gives 5.5, no kicks 5.6, and kicks of 200 km/s 5.9. Repeat runs move the median by up to 0.3.
- The source type barely matters for the mass. Its colour, corrected for dust, fits a K dwarf near 2.4 kpc or an evolved star near 6-7 kpc. The lens is 6.0 solar masses at 1.1 kpc in the first case and 5.7 at 1.5 kpc in the second.
- A neutron star (below 2.3 solar masses) has a total probability between about 2 in 10 million and 3 in 10,000. The range covers kicks, tail widening and all loopholes above. White dwarfs are far less likely, and ordinary stars were already excluded by their light.
- The lens moves at 125 +/- 25 km/s on the sky relative to local disc rotation. That suggests a kick or an old thick-disc orbit, but one object cannot tell which.

## Light and other photometry

- NEOWISE caught the event, which had not been used. W1 on 2016-09-22 was 1.45 +/- 0.05 times the baseline of 15.47 mag; the Gaia model predicts 1.54. Its fitted source share of the W1 light is 0.83 +/- 0.11. BP and RP give 0.99 +/- 0.06 and 0.96 +/- 0.03.
- Light at the lens position is below 23% of baseline (delta chi2 = 4), so the lens is fainter than G = 20.1.
- Pan-STARRS shows a steady star in 2009-2014 (scatter 0.03-0.05 mag in all five bands). It has no data during the event.
- No useful 2016 ground data were found. ZTF started later and returns no light curve here, PTF has one image (2014), and the star is too faint for ASAS-SN. ATLAS forced photometry was requested, but its queue did not reach the job, so it is untested. These data therefore do not tighten the parallax.

## Injection checks

- With no neighbour, all 92 fake events at the real epochs gave the right sign of u0. None of the 40 lenses of 1.4 or 2.1 solar masses passed as a black hole (best mass above 2.5 and 2.5 excluded at delta chi2 above 9). All 20 of 5.3 solar masses did, and the median recovered mass was 5.9.
- With a 19% neighbour at 27 mas, a fit that ignores it picks the wrong sign in most cases, and 7 of 20 lenses of 2.1 solar masses pass as black holes. So the close-neighbour loophole is real, and imaging is worth doing.

## What would settle it

- **Lens position.** Mid-2027: 176 +/- 15 mas from the source at position angle 269 +/- 5 deg. Then 192 mas (2028.5), 208 mas (2029.5) and 225 +/- 18 mas (2030.5). A black hole or neutron star should show nothing there; any star at that spot would overturn the result.
- **Mimicking neighbour.** Look inside 45 mas at position angle 158-185 deg for a star only 0.7-2.3 mag fainter than the source. This is closer and brighter than the finding's target, and at or inside the width of Keck and HST images. It needs PSF fitting or aperture masking, not only a deep image.

## Limits

- The odds assume Gaussian errors apart from the widening quoted, and a rate of odd shifts taken from the finding.
- The neighbour is assumed to move with the source. The Lindegren formula is an approximation to Gaia's real image fitting.
- The same Gaia epochs are used as in earlier work, so this does not confirm the deflection independently. A lens made of two close dark objects is not tested.
- Some choices came after seeing data: the 5-sigma clip (which removed nothing), the 2.3 solar mass neutron star limit, and the 15% companion rate.
- Claude (Anthropic) did the analysis and drafting under the author's direction.

To rerun, run from the code folder `scan.py`, `nest.py 0`, `nest.py 1`, `nest.py 2`, `galactic.py 1` and `predict.py` in that order (numpy, scipy, numba, pandas, astropy, dynesty, psutil).
