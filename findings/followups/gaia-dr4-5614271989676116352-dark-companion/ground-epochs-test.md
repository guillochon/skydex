---
parent: gaia-dr4-5614271989676116352-dark-companion
id: ground-epochs-test
title: "New positions from 2010 to 2024 follow the predicted orbit: companion about 12 solar masses, above 4.8"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "Unused DECam and VPHAS+ images and a new Pan-STARRS1 tie land where the Gaia-only orbit predicts, not on a straight line. The companion is about 12 solar masses (97.5% above 4.8). Normal stars fail. No velocity exists yet."
reproduce:
  command: python3 findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/combined.py
  files:
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/combined.py
      label: Orbit against smooth curves (run from its own folder)
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/variants.py
      label: Main mass fit (variants.py gaia,new,new_ztf out; minutes each; the other scripts read its output)
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/stress_tests.py
      label: Stress tests (stress_tests.py var 0) and simulated orbits (stress_tests.py inj 0 60)
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/target_epochs.csv
      label: Epoch means of the star, with errors from the control stars
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/epochs.csv
      label: The same epoch means for every control star
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/target_images.csv
      label: Position of the star on each image
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/injections.csv
      label: Simulated orbits and the masses recovered from them
    - path: findings/followups/gaia-dr4-5614271989676116352-dark-companion/code/ground-epochs-test/epoch_astrometry_raw.csv
      label: Gaia DR4 epoch astrometry as served by the archive
  data_inputs: "Gaia DR4 epoch astrometry and source table (ESA); Pan-STARRS1 DR2 detections (MAST); DECam images (NOIRLab); VPHAS+ and VVVX images (ESO)"
images:
  figure: findings/followups/gaia-dr4-5614271989676116352-dark-companion/assets/ground-epochs-test/positions.webp
  figure_caption: "Left: new positions against the range predicted from Gaia alone. Middle: companion mass. Right: predicted velocity change from 2027.0, with 150 allowed orbits."
evidence:
  - label: Companion mass
    value: "about 12 solar masses (68%: 7-22); 97.5% above 4.8"
  - label: Fit to the 20 new ground values
    value: "chi-squared 23 for the median orbit predicted from Gaia alone, 85 for straight-line motion"
  - label: Simulated companions of 4.4 solar masses or less
    value: "0 of 270 with a lower limit as high as this star's"
  - label: Normal stars as the companion
    value: "ruled out: a close pair gives an orbit at least 2.9 times too small"
  - label: Best velocity test
    value: "one spectrum in early 2027, then one a year; about 13 km/s expected by early 2029 (2-30)"
---

## Findings

The heavy companion passes an independent test. I measured the star on images the finding did not use, taken before, during and after Gaia's 2014.8–2020.0 data. They follow the orbit that Gaia alone predicts. This is still a candidate, because no velocity has been measured.

![New positions, companion mass and predicted velocity.](findings/followups/gaia-dr4-5614271989676116352-dark-companion/assets/ground-epochs-test/positions.webp)

### The new positions

I used 11 VPHAS+ images from 2012, 5 DECam images from January 2017, 2 DECam images from April 2024, and a new tie of 64 Pan-STARRS1 exposures. Each image was tied to nearby Gaia stars. I treated 159 control stars of similar brightness and colour the same way, and their scatter sets the errors: about 3–7 mas for most epochs.

- **Prediction first.** I computed the Gaia-only prediction for April 2024 before measuring those images: 8 mas east (68% range 2–11). The images give 12 ± 4. Straight-line motion gives −6.
- **All epochs together.** For the 20 ground values, the median orbit predicted from Gaia alone has χ² of 23, and the best sixth have 15 or less. Straight-line motion has 85.
- **Smooth curves fail.** Fitted to Gaia plus the new positions, the orbit's χ² rises by only 13, to 184. Curves of order 2 to 6 rise by 53–111, to between 222 and 473.
- **A caution.** 9 of 95 control stars also miss their own straight lines by this much or more. Blends and faint binaries among them probably cause this. The evidence is the match to the predicted orbit, not the miss alone.

### Companion mass

| Fit | Median mass | 97.5% lower limit |
|---|---|---|
| Gaia + new positions, my sampler | 13.2 | 5.3 |
| Gaia + new positions, the finding's sampler | 11.4–11.7 | 4.8–5.2 |
| Gaia alone | 10.1 | 3.3 |
| New positions and the finding's ZTF table | 12.6 | 5.5 |
| Without the 2024 images | 10.9 | 4.2 |
| Without Pan-STARRS1 | 11.4 | 4.5 |
| Ground errors doubled | 12.1 | 4.3 |
| Gaia errors raised by half | 9.9 | 3.7 |
| Scan-angle and colour terms left free | 10.0 | 4.0 |
| Without the first six Gaia transits | 10.6 | 4.2 |
| Odd / even transits only | 7.6 / 12.6 | 3.1 / 4.6 |
| One Gaia field of view / the other | 12.5 / 7.0 | 5.4 / 2.8 |

Masses are in solar masses. Rows from the third down use the finding's sampler on my data. The period is 13 years (68% range 11–20). Without the first six transits, the finding's Gaia-only limit fell to 2.0. With the new positions it stays at 4.2.

I also fitted 270 simulated orbits with true masses of 1.4 to 4.4 and periods of 6–40 years. None gave a lower limit of 4.8 or more; the highest was 3.6. Two gave a median as high as this star's.

### Is it a black hole?

- **Normal stars fail.** Light from the companion shrinks the motion Gaia sees. The best close pair of ordinary dwarfs gives an orbit at least 2.9 times too small (97.5% limit). A massive white dwarf with a faint star, or a single neutron star of 2.2 solar masses, also falls short.
- **The colours show one star.** From g to W2 the target matches field stars of the same Gaia colour within 2 times their scatter. In u it is 0.5 mag fainter than they are, so there is no sign of a hot white dwarf.
- **No blend is visible.** The star fits a single point source as well as similar stars do, down to 0.6″ image quality. Gaia flags no blended or double-peaked transits. The neighbour 4.8″ away is cleanly separated.
- **Two neutron stars are nearly excluded.** A pair of 2.2 solar masses each would total 4.4. The chance that the mass is that low is about 1–2%, given these assumptions.

A single black hole is the simplest explanation. Two compact objects that include a black hole would look the same.

### Velocity test

I found no spectrum of this star in the Keck archive (HIRES, LRIS, ESI, DEIMOS) or among ESO raw data. The SDSS, DESI and Gemini archives could not be checked. It is too faint for a Gaia velocity.

- **When:** take one spectrum in early 2027 and one each year after. The next close approach is near 2028.8, but could fall anywhere from 2026 to 2036.
- **Expected change from 2027.0:** 8 km/s by 2028.25 (68% range 1–22) and 13 km/s by 2029.25 (2–30).
- **What would count against it:** no change above 1 km/s in yearly spectra from 2027 to 2031. The orbit allows that only 2% of the time. Precision must be 1 km/s or better.

## Caveats

- The Gaia data still carry most of the weight. An unknown Gaia fault in this star would affect every fit.
- Only two images, from one night, reach past 2020. Removing them changes the limit from about 5 to 4.2.
- The January 2017 positions sit about 5 mas west of the Gaia orbit, roughly twice their error. Allowing a 5 mas offset shared by all ground data lowers the limit to 3.9.
- The mass assumes a normal dwarf about 2 kpc away, using the finding's brightness estimate. A more distant giant would need an even heavier companion.
- After seeing the images, I dropped two u-band images as too noisy, and two DECam frames from 2012 and 2014 because they were out of focus. The VVVX images (2018–2019) fall inside the Gaia span and only served as a check. The ZTF service was down, so I used the finding's ZTF table in one row only.
- I also switched to the finding's faster sampler for the stress tests after checking that the two agree.
- Claude did the analysis and drafting under James Guillochon's direction.
