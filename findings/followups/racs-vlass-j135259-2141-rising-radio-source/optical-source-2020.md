---
parent: racs-vlass-j135259-2141-rising-radio-source
id: optical-source-2020
title: "A new optical point source appeared at the radio position in February 2020"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-22"
summary: "One DECam z image from 2020-02-10 shows a new z = 21.4 point source 0.12″ from the radio position, 23 months before the first radio detection. It is absent in other epochs. The radio rise is confirmed; the redshift and class stay open."
evidence:
  - label: "Optical source"
    value: "2.79 ± 0.22 nMgy (z = 21.39 AB) on 2020-02-10, 7.8σ against the scatter on field galaxies and 12.5σ against blank sky. Absent in z on 2019-08-15 and 2024-01-09. Seen in one exposure only."
  - label: "Position"
    value: "0.12″ from the radio position (radio error 0.10″ per axis) and 1.22″ from the galaxy centre. The radio source itself is 1.33″ from the galaxy centre."
  - label: "Radio rise"
    value: "Beam-sized fits give 3 GHz flux densities below 0.45 mJy (2019-07-04), 1.85 (2022-02-12) and 4.10 mJy/beam (2024-09-29). The entry quoted single-pixel values, which are 16–22% lower."
  - label: "Other optical data"
    value: "ATLAS (2015–2026) and ZTF difference images (2018–2023) show no significant flare, but neither reaches z = 21.4 in single nights near the DECam date."
images:
  figure: findings/followups/racs-vlass-j135259-2141-rising-radio-source/assets/optical-source-2020/radio-optical.webp
  figure_caption: "Top: radio light curve (ASKAP values from the entry, VLASS remeasured here) with the date of the optical source. Bottom: DECam z images; the point source at the radio position (red ticks) is present only on 2020-02-10."
reproduce:
  command: "cd findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020 && python3 decam_diff.py WORKDIR && python3 vlass.py WORKDIR && python3 decam_position.py WORKDIR"
  data_inputs: "Public images: DECam from the NOIRLab archive, VLASS Quick Look from CADC, ZTF difference images from IRSA, VST-ATLAS from ESO. Catalogues: Legacy Survey DR10, Gaia DR3, RACS from CASDA. ATLAS forced photometry needs a free token. Raw data are not committed."
  files:
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/README.md
      label: "Run order, inputs and what each file holds"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/decam_diff.py
      label: "DECam difference photometry"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/decam_diff.csv
      label: "Flux in the DECam exposures (26 of 33 measurable), with blank-sky and galaxy controls"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/decam_position.json
      label: "Position in the Gaia frame and centroid injections"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/event_checks.json
      label: "Shape and asteroid checks"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/vlass_flux.csv
      label: "VLASS fits"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/vlass_results.json
      label: "VLASS flux scale, astrometric ties and offset"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/ztf_diff.csv
      label: "ZTF difference photometry"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/atlas_limits.json
      label: "ATLAS controls, gaps and recovered flares"
    - path: findings/followups/racs-vlass-j135259-2141-rising-radio-source/code/optical-source-2020/askap_unmeasured.csv
      label: "ASKAP images from 2025–2026 that still need measuring"
---

## The optical source

The Dark Energy Camera (DECam) observed this field 33 times between 2015 and 2024. We subtracted the other epochs in the same band from each image, which worked for 26 of them. One image, a 123 s z-band exposure from 2020-02-10 05:59 UT (programme 2020A-0399), shows a new point source at the radio position. Its flux is 2.79 ± 0.22 nMgy, or z = 21.39 AB before extinction. The same fit on 18 field galaxies scatters by 0.36 nMgy, so the source is 7.8σ against galaxy residuals and 12.5σ against blank sky.

The source is absent in z on 2019-02-19, 2019-07-14, 2019-08-15 and 2024-01-09, and in i on 2021-03-17 (−0.07 ± 0.12 nMgy). It therefore appeared less than 179 days before the detection, if it appeared once, and had faded below the i-band limit within 401 days. No g or r image shows a comparable change, but none was taken between June 2019 and March 2023.

**One exposure.** There is no second image to confirm it. These checks argue against an artefact or a passing object:

- The archive's mask flags no bad pixels at the source, and the source is too wide for a cosmic ray.
- It is slightly broad. A round fit gives a width of 1.26″ against 1.01″ for stars, which 1.4% of injected point sources reach. An elliptical fit gives 1.20″ × 0.91″, and 20% of injected sources come out as long. Galaxy light left by the subtraction could widen it, and so could motion.
- The nearest known asteroid was 58″ away. An unknown one could leave a trail short enough to look like this source (typically 0.6″). The density of known asteroids of this brightness predicts 6 × 10⁻⁶ of them within 0.15″ of the radio position over all 33 images. Unknown asteroids raise that number, but not enough to matter.

## Position

We tied the DECam image to 10 Gaia stars. The optical source is at RA 208.247022, Dec −21.693183, ±0.03″ per axis. That is 1.22″ from the galaxy's catalogue centre.

We tied each VLASS epoch to the optical frame with 10–19 field sources that have optical counterparts. The mean radio position is RA 208.247003, Dec −21.693155, ±0.10″ per axis, and 1.33″ from the galaxy centre. The offset in the entry (1.25″) holds. The radio and optical sources are 0.12″ apart, which agrees within the errors.

The galaxy has no clear bulge. Its centre shifts by 0.1–0.2″ with the method used, so the offset from the light centre is secure, but the galaxy's dynamical centre is not known. The radio position lies along the major axis, inside the visible disk.

## Radio light curve

The entry's VLASS "peaks" are the brightest single pixels, which miss flux when the source falls between pixels. Fits with the image's own beam give:

| Date | 3 GHz beam fit (mJy/beam) | Integrated (mJy) | Entry |
|---|---|---|---|
| 2019-07-04 | −0.06 ± 0.15 | – | < 0.46 |
| 2022-02-12 | 1.85 ± 0.13 | 2.17 | 1.55 |
| 2024-09-29 | 4.10 ± 0.15 | 4.82 | 3.20 |

About 50 field sources show that the flux scales of the three epochs agree within 5%, so the rise is real. The target's ratio of integrated to fitted flux (1.17 and 1.18) is typical of the field sources, so the source is unresolved. The late-2024 slope between 1.37 and 3 GHz becomes α = −0.86 instead of −1.18.

The RACS catalogues list the source in early 2022 at 1.95 ± 0.23 (0.89 GHz), 3.46 ± 0.28 (1.37 GHz) and 2.00 ± 0.28 mJy/beam (1.66 GHz). None of 34 field sources rises as steeply from 0.89 to 1.37 GHz. The three images span four months, so this could be a spectral peak near 1.4 GHz or real variability in that time.

The radio source was not detected at 1.37 GHz on 2021-02-18 (< 1.1 mJy, 3σ, from the entry's value), 374 days after the optical source. The first detection came on 2022-01-21, 711 days after it. If the optical source marks the start, the flux density has since grown roughly in proportion to time (power-law index 1.2 at 1.37 GHz and 0.95 at 3 GHz).

**Newer images exist.** CASDA lists eight ASKAP images from August 2025 to November 2026, at 855, 887 and 1367 MHz. They need a CASDA login, which we did not have, so they are not measured. They are listed in `askap_unmeasured.csv` and would show whether the source is still rising.

## Other optical data

- **ATLAS**, December 2015 to December 2026: no 20-day stack at the radio position exceeds 2.7σ, and none at four control positions exceeds 3.1σ. We added artificial flares of constant brightness at random dates before February 2022. We recover 89% of 200-day flares at 20.0 mag, 78% of 100-day and 63% of 50-day ones. Most losses at bright magnitudes fall in the yearly gaps when the field is near the Sun. One gap runs from 2019-08-12 to 2020-01-03, just before the DECam image. The DECam source (10 μJy) is below the ATLAS depth for a 20-day stack (5σ ≈ 22 μJy).
- **ZTF**, 226 difference images from March 2018 to April 2023: no significant detection. The images of 2020-02-09, one night earlier, reach only 18–19 mag. The next deep image, on 2020-03-05, gives 1.4 ± 3.4 μJy in g. The r-band stack for March–July 2020 is 3.1 ± 1.8 μJy above the other seasons, and 32 of 245 sky positions do as well or better.
- **VST-ATLAS** u band, 2020-01-28, 13 days before the DECam image: 3.3 ± 1.1 μJy above DECam u images from 2021. We do not count this as a detection. Five of 641 blank positions reach that value, and the two u bands differ by 15–23% on the two brightest blue galaxies in the field.
- **WISE** and **Pan-STARRS**: no flare in the public photometry.

## Distance and energy

No spectrum exists in the archives we searched, and DESI DR1 has none. The Legacy Survey DR10 photometric redshift is 0.033, with a 95% range of 0.013–0.107. Such estimates are poorly tested for faint blue galaxies. The chance of finding a galaxy this bright within 1.35″ of a random position is 8 × 10⁻⁴.

| Assumed z | Distance (Mpc) | Optical source M_z | Offset (kpc) | νL_ν at 1.37 GHz, Nov 2024 (erg/s) |
|---|---|---|---|---|
| 0.013 | 58 | −12.5 | 0.4 | 4 × 10³⁷ |
| 0.033 | 150 | −14.6 | 0.9 | 3 × 10³⁸ |
| 0.107 | 511 | −17.2 | 2.7 | 3 × 10³⁹ |

We found no Swift, Chandra, XMM-Newton, NuSTAR or NICER pointing that covers the position. The only X-ray limit is the eROSITA all-sky survey, whose nearest source is about 50″ away.

## What this means

Measured: a point source appeared in the optical, within 0.12″ of a radio source that was first detected 23 months later and has brightened since. Inferred: both come from one event. Chance alignment with an unrelated transient in the same galaxy is unlikely but cannot be excluded from one image.

The data do not settle the class:

- **Tidal disruption event.** Radio emission that starts years after the optical flare is common in these events, at 10³⁷–10³⁹ erg/s ([Cendes et al. 2024](https://doi.org/10.3847/1538-4357/ad5541)). That matches for most of the redshift range. The offset would then need a black hole away from the light centre.
- **Supernova.** An off-centre point source in a blue disk is what a supernova looks like. The radio luminosity, 2 × 10²⁹ erg/s/Hz at z = 0.033, is thousands of times the mean peak found by [Bietenholz et al. 2021](https://doi.org/10.3847/1538-4357/abccd9) (10²⁵·⁵), and it is still rising after more than four years. That would make it an extreme case.
- **Off-axis jet or young compact remnant.** Late, slow radio rises are expected here too. The optical source would be the supernova that came with it.
- **Active nucleus.** WISE shows no sign of hot dust, and the offset argues against it, but variability in an off-centre nucleus is not ruled out.

A spectrum of the galaxy is the most useful next step, followed by the eight unmeasured ASKAP images and any other image taken between September 2019 and mid-2020.

## AI assistance

Claude (Anthropic) wrote the code, ran the analysis and drafted this text for James Guillochon. The ASKAP forced photometry in the figure is the entry's own and was not remeasured.
