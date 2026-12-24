---
parent: gaia-dr4-j0839-4758-hypervelocity-star
id: nir-ground-parallax-inflated-wd
title: "J0839-4758 has the colours of a cool white dwarf but is too distant to be a normal one"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "A new Ks detection and J, H, Ks photometry fit no ordinary or halo dwarf at this distance, but do match cool white dwarfs. Ground images alone disfavour a nearby white dwarf at 3 sigma, so an inflated supernova survivor fits best."
reproduce:
  command: python3 findings/followups/gaia-dr4-j0839-4758-hypervelocity-star/code/nir-ground-parallax-inflated-wd/verify.py
  files:
    - path: findings/followups/gaia-dr4-j0839-4758-hypervelocity-star/code/nir-ground-parallax-inflated-wd/verify.py
      label: Recomputes the photometry, template test and ground parallax from the bundled tables
    - path: findings/followups/gaia-dr4-j0839-4758-hypervelocity-star/code/nir-ground-parallax-inflated-wd/nir_epochs.csv
      label: Forced J, H and Ks fluxes, one row per VVVX frame
    - path: findings/followups/gaia-dr4-j0839-4758-hypervelocity-star/code/nir-ground-parallax-inflated-wd/ground_astrometry.csv
      label: Ground positions relative to the Gaia prediction, one row per image
  data_inputs: "VVVX and VPHAS+ pawprints (ESO archive), DECam community-pipeline images (NOIRLab archive), DSS plate scans, 2MASS, Gaia DR3 and DR4"
images:
  figure: findings/followups/gaia-dr4-j0839-4758-hypervelocity-star/assets/nir-ground-parallax-inflated-wd/figure.webp
  figure_caption: "Top: the star on three old plates, on DECam and in the new Ks stack. Bottom left: it is bluer in G - Ks than field and halo dwarfs and lies with white dwarfs. Bottom right: ground positions against the motion of a normal white dwarf at 80 pc."
evidence:
  - label: Near-infrared photometry
    value: "J = 18.475 +/- 0.032, H = 18.164 +/- 0.088, Ks = 18.156 +/- 0.127 (2MASS system). Ks is a new 8.5 sigma detection from 19 frames"
  - label: Ordinary and halo dwarfs
    value: "Best chi2 of 7,738 real stars at the measured dust: 73.8 (disc) and 16.4 (halo), 4 colours. Those fits also need 4,000 to 7,000 km/s"
  - label: White dwarfs
    value: "Best chi2 1.5 with free dust, but a normal white dwarf would be at 71 to 88 pc (parallax 11 to 14 mas)"
  - label: Ground-only parallax
    value: "-4.9 +/- 5.2 mas from 33 images (2017 to 2019). It disfavours 11.3 to 14.2 mas at 3.1 to 3.7 sigma, without Gaia's parallax"
  - label: Ground-only motion
    value: "Matches Gaia to +7.4 +/- 5.6 and +1.0 +/- 6.5 mas/yr. Also seen on plates from 1976, 1979 and 1991"
  - label: Size
    value: "At 1.03 to 1.5 kpc it is 5.3 to 6.0 mag brighter than white dwarfs of its colour, so about 11 to 16 times wider"
---

## Findings

**Best reading: a swollen white dwarf that survived a supernova, not a K dwarf.** There is still no spectrum, so this is not proof. Claude did the analysis and the drafting.

### Near-infrared light

The earlier follow-up measured J and H and gave only a limit in Ks. I measured the VVVX frames again with fixed positions from Gaia, 0.68 arcsec apertures and 2MASS zero points. Adding 19 Ks frames gives a detection.

| Band | Magnitude | Signal to noise | Frames |
|---|---:|---:|---:|
| J | 18.475 ± 0.032 | 34 | 4 |
| H | 18.164 ± 0.088 | 12 | 2 |
| Ks | 18.156 ± 0.127 | 8.5 | 19 |

- **Injected stars:** I added fake stars of the target's brightness at 60 blank positions. Leaving out positions that sit on an uncatalogued source (3 or 4 per band), all were recovered above 3 sigma. The median flux was right to 1% in J and H and 3% in Ks.
- **Blank positions:** 1, 3 and 4 of the 60 were as bright as the target in J, H and Ks. These are mostly red stars that Gaia does not list. DECam shows one clean source here.
- **Aperture size:** apertures of 0.51 and 1.02 arcsec change J and H by under 0.02 mag. Ks ranges from 18.07 to 18.26 in the 11 better frames.
- **Field stars:** 185 stars of like brightness and BP − RP have a median G − Ks of 2.69. The target has 1.97, bluer than all of them. This confirms the near-infrared deficit found before and extends it to Ks.

### Which real stars match?

I compared four colours with real stars from Gaia and 2MASS, adding dust to each one: 3,998 nearby disc stars, 3,740 fast halo stars and 106 white dwarfs. No model spectra are involved.

| Stars | Best chi2, any dust up to A_V = 2.2 | Best chi2, dust set by distance | Distance and sky speed of that fit |
|---|---:|---:|---|
| Disc | 15.0 | 73.8 | 4.4 kpc, 3,900 km/s |
| Halo | 10.2 | 16.4 | 7.8 kpc, 7,100 km/s |
| White dwarfs | 1.5 | 3.1 | 0.08 kpc, 72 km/s |

- "Dust set by distance" uses the parent finding's 904-star curve. With 30% less dust the best halo fit has chi2 14.2 at 6.9 kpc, and with 30% more it has 78.
- Halo K dwarfs (absolute G of 6 to 9) reach only 19.9, 56.7 and 114.6 for 0.7, 1 and 1.3 times the dust.
- **Control:** I ran the free-dust test on 90 ordinary faint field stars. Their median best chi2 against dwarfs is 0.1, and 95% are below 2.5. Two of the 90 do as badly as the target (10.2).
- With free dust, halo stars are disfavoured (p = 0.02) but not excluded. The distance and dust make the case stronger. A very carbon-rich halo star is not in the sample and stays possible.

### Is it just a nearby white dwarf?

This is the awkward case. The colours and the motion alone look like a normal cool white dwarf at 71 to 88 pc moving at 63 to 79 km/s. Only its parallax says otherwise, so I tested the parallax without using Gaia's value.

- I measured 33 DECam, VPHAS+ and VVVX images from 2017 to 2019 against nearby Gaia stars. The fit has free position, motion and parallax.
- The parallax is **−4.9 ± 5.2 mas**. The error is the scatter of 159 field stars of the same brightness, whose median is +1.1 mas.
- That disfavours 11.3 to 14.2 mas at 3.1 to 3.7 sigma (delta chi2 of 10 to 14). Gaia itself disagrees with those values by about 40 sigma or more.
- This test is too coarse to check the 1.62 mas bound limit. The unbound claim still rests on Gaia.
- **Gaia's error tail:** I looked at 28 of 48 equal slices of Gaia DR4 source numbers, for stars with G of 19.3 to 20.6, motion over 150 mas/yr and RUWE below 1.1. 4,303 of them have clean data like the target (30 or more visibility periods, no double peaks, excess noise below 0.5 mas). None has a negative parallax. Without the cleaning there are 10 negative values in 7,997, down to −32 sigma. So the quality cuts matter, and the target passes them. This sample cannot test odds as small as the quoted 5.4 sigma.

### How big is it?

| Distance | Absolute G | Excess over white dwarfs of this colour | Width compared with them |
|---|---:|---:|---:|
| 0.62 kpc (bound limit) | 10.6 | 4.2 mag | 7 times |
| 1.03 kpc (3 sigma floor) | 9.3 | 5.3 mag | 11 times |
| 1.5 kpc | 8.4 | 6.0 mag | 16 times |

It would be oversized even at the bound limit. Inflated radii are a known trait of supernova survivors, and models that shrink after mass loss and heating reproduce the cooler ones ([Shen 2025](https://doi.org/10.3847/1538-4357/adb42e)).

### Old plates

The star is on all three plates, near the place Gaia's motion predicts.

| Plate | Offset from prediction (E, N) | Blank positions that look as good |
|---|---|---:|
| 1976.99 blue | −0.23, +0.47 arcsec | 0.7% |
| 1979.17 infrared | +0.49, −0.37 arcsec | 0.7% |
| 1991.10 red | +1.35, +0.45 arcsec | none of 150 |

Field stars of like brightness scatter by 0.4 to 0.5 arcsec on each axis. The 1991 image is blended with a G = 17.85 star, which probably explains its larger offset. DECam shows nothing at the three old positions, down to about 6% of the target's flux in i (3 sigma). A fixed star did not mimic the plate detections.

### Where it came from

I did not repeat the earlier path tracing. The backward path crosses the Vela remnant on the sky, but a random direction would do so 36% of the time. For Vela Junior, which it misses, the chance is 12%. Neither is evidence of a link, and the remnants' distances and ages already rule them out.

### Confidence

My rough odds, as judgment: 80% an inflated supernova survivor, 15% an odd halo star such as a carbon-rich one, 5% something else, including a normal white dwarf with a badly wrong parallax.

The comparison with white dwarfs and the ground parallax were added after I saw the infrared colours. The aperture was fixed beforehand.

### Still open

- One low-resolution optical spectrum would settle the type. Carbon, oxygen or magnesium lines with no hydrogen would mean a survivor. Hydrogen, calcium and molecular bands would mean a halo star.
- The radial velocity is unknown, so the launch place and full speed are too.
