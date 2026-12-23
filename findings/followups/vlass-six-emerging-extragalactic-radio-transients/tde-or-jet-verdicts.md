---
parent: vlass-six-emerging-extragalactic-radio-transients
id: tde-or-jet-verdicts
title: "One of the six radio sources is a good candidate for a hidden stellar disruption; most of the rest look like jets"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "All six radio rises hold up. J0006−3322 is the best tidal disruption candidate: a cooling dust echo, no optical flare, then rising-spectrum radio. J0738+3628 looks more like an active nucleus flaring. Two infrared colour claims in the entry do not hold."
evidence:
  - label: "Radio rises"
    value: "All six confirmed at 3 GHz with field sources as controls"
  - label: "J0006−3322 dust echo"
    value: "W1 +46%, W2 +120% after mid-2020; dust cooled from above about 1200 K to about 720 K; about 1 × 10⁵¹ erg radiated if z = 0.19"
  - label: "J0006−3322 optical"
    value: "No flare above about 10 µJy in ATLAS outside the 2020 season gap"
  - label: "J0738+3628"
    value: "z = 0.1980 (DESI), black hole about 2 × 10⁸ solar masses, optical rise lasting at least 1.2 years, weak active-nucleus lines"
  - label: "J2202+0530 at 888 MHz"
    value: "Flickers by 23% (field sources 3–14%), so probably smaller than about 1 parsec"
  - label: "Corrected infrared colours"
    value: "Before 2020, W1−W2 was 0.14 ± 0.08 in J0006−3322 (entry: about 0.7) and −0.13 ± 0.07 in J2202+0530 (entry: 0.50)"
images:
  figure: findings/followups/vlass-six-emerging-extragalactic-radio-transients/assets/tde-or-jet-verdicts/figure.webp
  figure_caption: "The two sources with an infrared flare. Rows: change in infrared flux, change in optical flux, and radio flux density. Error bars are 1σ. Gaia and ZTF use different apertures and filters. The LoTSS point is a mean over several years."
reproduce:
  command: "Follow code/tde-or-jet-verdicts/README.md in an empty work folder; the tables there hold the measured values"
  data_inputs: "VLASS images (CADC), RACS and VAST catalogues (CASDA), LoTSS DR3, NEOWISE single exposures, ZTF images (IRSA), ATLAS forced photometry (free account), Gaia DR4, eROSITA DR1, Swift, DESI DR1, SDSS, Legacy Surveys DR10. Raw data are not committed."
  files:
    - path: findings/followups/vlass-six-emerging-extragalactic-radio-transients/code/tde-or-jet-verdicts/README.md
      label: "Run order, tables and notes"
    - path: findings/followups/vlass-six-emerging-extragalactic-radio-transients/code/tde-or-jet-verdicts/vlass_fluxes.csv
      label: "VLASS fluxes and in-band indices"
    - path: findings/followups/vlass-six-emerging-extragalactic-radio-transients/code/tde-or-jet-verdicts/wise_forced.csv
      label: "NEOWISE image photometry with controls"
    - path: findings/followups/vlass-six-emerging-extragalactic-radio-transients/code/tde-or-jet-verdicts/j0738_ztf_images.csv
      label: "ZTF image photometry of J0738+3628"
    - path: findings/followups/vlass-six-emerging-extragalactic-radio-transients/code/tde-or-jet-verdicts/vast_888mhz.csv
      label: "VAST 888 MHz epochs"
    - path: findings/followups/vlass-six-emerging-extragalactic-radio-transients/code/tde-or-jet-verdicts/equipartition.json
      label: "Radio sizes and energies"
---

## Verdicts

The question was which of the six, if any, are tidal disruptions (TDEs: a star torn apart by a black hole) and not new or flaring jets. The percentages are judgment, not a calculation.

| Source | Best reading | TDE | Active nucleus or jet | Main reason |
|---|---|---|---|---|
| J0006−3322 | TDE hidden by dust | ~60% | ~35% | Cooling infrared echo, no optical flare, radio after it with a rising spectrum |
| J0738+3628 | Flare of an active nucleus | ~20% | ~75–80% | Slow optical rise, active-nucleus lines, radio core already there, heavy black hole |
| J0847+2448 | Undecided | ~35% | ~60–65% | Rise and fade in radio only |
| J1526+3309 | Young or restarted jet | ~20% | ~75% | Steady for five years after switching on |
| J2202+0530 | Compact young jet | ~15% | ~80% | Still at its highest flux after eight years |
| 2MASX J1346+2812 | Core of a cluster's central galaxy | <5% | >90% | Black hole of about 5 × 10⁸ solar masses |

No optical spectrum was found for J0006−3322, J2202+0530, J0847+2448 or J1526+3309.

## Corrections to the entry

**The infrared colours of two sources.** The entry gives J0006−3322 a colour of W1−W2 ≈ 0.7 before its flare, close to that of an active nucleus. This comes from averaging catalogue detections. In 50 of 79 exposures before 2020 the source was too faint in W2 to be detected, so only upward noise counted. Measured on all the images, the colour was **0.14 ± 0.08**, normal for a galaxy without a strong active nucleus. It then became 0.50 ± 0.10 (2020.8–2022.0) and 0.71 ± 0.07 (after 2022.3).

The same bias affects J2202+0530 (113 of 156 exposures). Its colour went from −0.13 ± 0.07 (2014–2019) to 0.18 ± 0.09 (after 2022.3). A small W2 rise is possible (2.5–3σ), but the reddening from 0.50 to 0.82 is not confirmed, and the source does not reach active-nucleus colours.

**Smaller changes.** We measure 3.54 ± 0.15 mJy for J0006−3322 in 2024, where the entry has 2.89 mJy from the brightest pixel; that image is slightly smeared. J0738+3628 now has a spectroscopic redshift, 0.1980.

## Radio

We fitted a beam-sized source to each VLASS image and took the noise from about 900 blank positions. Field sources stay constant to about 5–15%.

| Source | 3 GHz flux density (mJy) and year |
|---|---|
| J2202+0530 | 1.45 ± 0.14 (2017.7), 5.07 ± 0.20 (2020.6), 7.72 ± 0.16 (2023.1), 8.17 ± 0.17 (2025.8) |
| J1346+2812 | 0.77 ± 0.14 (2017.8), 2.18 ± 0.15 (2020.7), 4.14 ± 0.13 (2023.1), 3.55 ± 0.15 (2025.8) |
| J0006−3322 | 0.23 ± 0.14 (2019.5), 2.81 ± 0.15 (2022.1), 3.54 ± 0.15 (2024.7) |
| J0738+3628 | 2.10 ± 0.14 (2019.3), 5.50 ± 0.14 (2021.9), 2.86 ± 0.16 (2024.6) |
| J0847+2448 | 0.35 ± 0.11 (2019.3), 2.21 ± 0.13 (2021.8), 1.17 ± 0.14 (2024.5) |
| J1526+3309 | 0.03 ± 0.12 (2017.9), 1.97 ± 0.16 (2020.7), 2.11 ± 0.18 (2023.1), 2.09 ± 0.14 (2025.7) |

**Slope on a single date.** Only three sources have VLASS images that carry a 2–4 GHz slope. J2202+0530 has −0.29 ± 0.20 (2020) and −0.23 ± 0.14 (2023). J1526+3309 has −0.14 ± 0.38 and −0.43 ± 0.40. J0847+2448 has −0.63 ± 0.67. Few field sources were bright enough to test these. For J0006−3322 we have pairs of dates: +1.22 ± 0.29 between 1.66 and 3 GHz, 29 days apart in early 2022, and +1.04 ± 0.18 between 0.89 and 3 GHz in 2024. Both mean the source is opaque at low frequency, although the first rests on one RACS detection of 6σ.

**J2202+0530 flickers.** The public VAST catalogue has ten 888 MHz epochs from 2023.5 to 2025.3, between 2.4 and 6.3 mJy. The scatter is 23%, against 3–14% for 19 field sources. If this is scintillation in our Galaxy, the source is smaller than about 0.4 milliarcseconds, or about 1 parsec. That fits a compact jet, and also a TDE outflow.

None of the six is in NVSS or FIRST.

## J0006−3322, the best TDE candidate

**Infrared.** We summed every NEOWISE exposure at the galaxy's position. After mid-2020 the flux was higher by 46% in W1 and 120% in W2. Stars in the same images changed by at most 9% and 37% of the galaxy's flux. W1 peaked near 2020.9 and faded, while W2 stayed high to the end of 2023. The dust therefore cooled, from above about 1200 K to about 720 K (620–850 K). At the photometric redshift of 0.19 ± 0.04 the peak luminosity is about 1.6 × 10⁴³ erg/s and the energy radiated by the end of 2023 is about 1.0 × 10⁵¹ erg (0.6–1.6 × 10⁵¹ for z = 0.15–0.24). If one short flash heated the dust, an echo lasting three years puts it about 0.4 parsec or more from the black hole.

**Optical.** ATLAS shows nothing above about 10 µJy from 2019.4 to 2022, or absolute magnitude about −18.5. There is a gap from 2020.05 to 2020.47, just before the infrared rise, in which a short flare could have been missed. ZTF does not cover this position.

**X-rays.** eROSITA saw no photons on 2020-05-28 (below 9 × 10⁴² erg/s, 3σ). This does not exclude a hidden source.

**Radio.** The source appeared between 2019.5 and 2022.1. If it is self-absorbed with a peak at 3–10 GHz in 2024, the radius is (1.5–3.5) × 10¹⁷ cm and the energy about 2 × 10⁵¹ erg, for energy fractions of 0.1 in electrons and field. The average speed since mid-2020 is 0.05–0.10c. The energy grows to about 10⁵² erg if the magnetic fraction is 0.001.

**Interpretation.** An infrared flare without an optical one, followed by radio, is what dust-obscured TDEs do. [WTP14adeqka](https://doi.org/10.3847/1538-4357/ae8536) is a published case with radio emission starting years after the infrared, and [Masterson et al. (2024)](https://doi.org/10.3847/1538-4357/ad18bb) give a sample of infrared-selected TDEs. The main alternative is an active nucleus that switched on in 2020 and stayed on; the W2 flux had not clearly faded by the last NEOWISE visit. The black hole mass, about 10⁷ solar masses, is only a rough guess from the galaxy's stellar mass.

## J0738+3628, probably an active nucleus

**Sequence.** The order in the entry holds: optical, then infrared, then radio. We measured 355 ZTF images directly, with field stars for calibration and eight galaxies as controls. In a 3″ aperture the galaxy brightened by 11.7 ± 1.5 µJy in g and 16.5 ± 1.1 µJy in r at 2020.0. The controls moved by about 2 µJy or less. Gaia DR4 (+17.5 µJy in G at 2019.8) and ATLAS (+20.9 ± 2.7 µJy in o) agree.

**The rise was slow.** The excess was already +5.5 ± 1.5 µJy in r at 2018.85, and Gaia shows it at 2018.9. The rise therefore took at least 1.2 years, longer than in typical TDEs. The infrared peaked at 2020.8 with dust near 1000 K, radiated about 4 × 10⁵⁰ erg, and was gone by 2021.2. This requires dust within about 0.06 parsec.

**The host.** DESI took a spectrum on 2021-10-22, 20 days before the brightest VLASS image. It gives z = 0.1980 and a stellar velocity spread of 184 ± 17 km/s, so a black hole of about 2 × 10⁸ solar masses. The line ratios are those of a weak active nucleus (LINER). There are no high-ionisation iron lines. A black hole this heavy swallows most Sun-like stars whole.

**Radio before the flare peak.** The source was at 2.1 mJy in April 2019 and is in LoTSS at 144 MHz (0.45 ± 0.07 mJy, observed 2015–2019). Some of that may already belong to the slow rise. A TDE inside an active galaxy remains possible.

## The other four

- **J2202+0530.** ZTF is flat to 0.03 mag and ATLAS shows no flare above about 10 µJy. The spectrum peaks near 2–3 GHz and is falling slightly inside the VLASS band. Radio luminosity is about 1.0 × 10⁴⁰ erg/s at z = 0.12, but the two photometric redshifts disagree (0.121 ± 0.037 and 0.066 ± 0.014).
- **2MASX J1346+2812.** This is the central galaxy of a cluster (WHL J134604.0+281209). A Sun-like star would be swallowed whole by its black hole. NEOWISE is flat to 2–3%. Six Swift visits from 2010 to 2023 give 7 photons for 3.9 expected from background.
- **J0847+2448.** It rose and faded by half within three years, which suits a TDE, but there is no infrared or optical flare to support one. eROSITA saw no photons on 2020-04-29 (below 4 × 10⁴² erg/s).
- **J1526+3309.** It has been constant since 2020, with a flat or mildly falling spectrum and no infrared or optical flare.

## Choices, controls and limits

- We chose these after seeing the data: the split at 2020.5 for J0006−3322, the ZTF seeing correction fitted on images after 2020.9, the 3″ aperture, and looser cuts for the ZTF control galaxies.
- Energies, sizes and luminosities depend on photometric redshifts for all sources except J0738+3628 and J1346+2812.
- We used RACS and VAST catalogue values. The images need a CASDA login and were not measured.
- ATLAS measurements at blank positions near J0006−3322, J2202+0530 and J1346+2812 scatter by a few µJy, similar to J0006−3322. Blank positions for J0738+3628, J0847+2448 and J1526+3309 had not been delivered when we wrote this.
- We did not check the Transient Name Server. We found no paper naming any of the six.
- Gaia fluxes of extended galaxies can change with scan angle, so the ZTF images carry the optical case for J0738+3628.

## What would settle it

1. An optical spectrum of J0006−3322: a redshift, and whether it shows active-nucleus lines. A quiet or post-starburst galaxy would raise the TDE odds; broad lines or strong [O III] would lower them.
2. A 1–20 GHz spectrum of J0006−3322 on one date. A moving peak would give the expansion speed.
3. New 3 GHz fluxes of J0847+2448 and J0006−3322. A smooth fade favours a TDE; flickering at a steady level favours a jet.

Claude (Anthropic) did the analysis and drafted this follow-up at the author's request.
