---
parent: at2021yky-delayed-ghz-radio-rebrightening
id: inband-spectrum-archives
title: "The inverted radio spectrum holds within a single VLASS epoch; the source fits a slow outflow of about 0.05c"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "The 2–4 GHz slope inside the July 2024 VLASS image is +1.6 ± 0.25, so the inverted spectrum does not depend on combining dates. Equipartition gives about 0.04 pc and 0.05c since the optical flare. A new AGN jet is not excluded."
evidence:
  - label: "VLASS 3 GHz"
    value: "4.15 ± 0.13 mJy on 2024-07-24. −0.07 ± 0.12 (2019-03-23) and 0.20 ± 0.12 (2021-12-08) before that"
  - label: "Spectral index inside the VLASS band"
    value: "+1.59 ± 0.18 (noise), ± 0.25 with the scatter of 17 field sources; the highest in the field"
  - label: "Equipartition, if self-absorbed"
    value: "Peak 4.0–5.1 GHz, R = (1.1–1.5) × 10¹⁷ cm, E = (1.4–5.8) × 10⁵⁰ erg (90%, ε_e = ε_B = 0.1)"
  - label: "Speed"
    value: "0.05c if launched at the optical flare; 0.12c if 600 days later; 0.25c if 821 days later"
  - label: "Before the flare"
    value: "Not detected at 144 MHz in 2016: below 0.43 mJy (3σ, LoTSS DR3)"
  - label: "Other bands near the radio detection"
    value: "No infrared echo (W1 excess below 15% of the host, 3σ), no ultraviolet excess found (0.2 ± 0.4 mag), X-rays 7 counts for 2.3 expected"
images:
  figure: findings/followups/at2021yky-delayed-ghz-radio-rebrightening/assets/inband-spectrum-archives/radio.webp
  figure_caption: "Left: radio light curve. Middle: the slope measured inside the VLASS band and the self-absorbed spectra that fit it; the ASKAP points are from other dates. Right: the in-band index compared with the ASKAP-to-VLASS index for field sources."
reproduce:
  command: "Make a work folder as described in code/inband-spectrum-archives/README.md, then run fetch/*.py, vlass.py, vlass_controls.py and equipartition.py from inside it"
  data_inputs: "VLASS images (CADC), RACS catalogues (CASDA), LoTSS DR3 (ASTRON), ZTF and WISE (IRSA), Swift (HEASARC), GALEX (MAST), SDSS DR18, ATLAS forced photometry (free account). Raw data are not committed."
  files:
    - path: findings/followups/at2021yky-delayed-ghz-radio-rebrightening/code/inband-spectrum-archives/README.md
      label: "Run order, inputs and notes"
    - path: findings/followups/at2021yky-delayed-ghz-radio-rebrightening/code/inband-spectrum-archives/vlass.py
      label: "VLASS fluxes and in-band index"
    - path: findings/followups/at2021yky-delayed-ghz-radio-rebrightening/code/inband-spectrum-archives/vlass_controls.py
      label: "In-band index of field sources"
    - path: findings/followups/at2021yky-delayed-ghz-radio-rebrightening/code/inband-spectrum-archives/vlass_controls.csv
      label: "Field sources"
    - path: findings/followups/at2021yky-delayed-ghz-radio-rebrightening/code/inband-spectrum-archives/equipartition.py
      label: "Self-absorption and equipartition"
    - path: findings/followups/at2021yky-delayed-ghz-radio-rebrightening/code/inband-spectrum-archives/equipartition.json
      label: "Equipartition results"
---

## Radio fluxes and spectrum

We measured the VLASS images again. The 2024 flux agrees with the entry: 4.15 ± 0.13 mJy from a beam-sized fit, against 4.02 for its single pixel. The position is 0.06″ from the galaxy centre and the source is unresolved. The two earlier epochs are non-detections. Four field sources keep the same flux from epoch to epoch within about 10%.

The entry's index of +1.00 ± 0.12 joins 1.37 and 3 GHz images taken 106 days apart. That error leaves out variability. If the source is as small as we estimate below, scattering in our Galaxy alone could change either flux by roughly 30–50%, which is an index error of about 0.7.

VLASS covers 2–4 GHz at once, so one image also gives a slope. For this source it is **+1.59 ± 0.18**. We checked the method on 17 compact field sources that also have ASKAP 1.37 GHz fluxes. The median difference between the two indices is 0.01 and the scatter is 0.21, so we use ± 0.25 for the target. The highest index among the field sources is 0.87. The spectrum was therefore strongly inverted on one date, so this is not plain optically thin synchrotron emission. We assume self-absorption below; absorption by ionised gas in front of the source is also possible.

**Did it keep rising?** A uniform self-absorbed source with this slope would have had 0.6–0.75 mJy at 1.37 GHz in July 2024. ASKAP found 1.84 mJy in November, about 2.8 times more. Scintillation, or a source that is not uniform, could account for this, so we call the later rise likely but not shown.

**Newer data.** We found no VLASS epoch after July 2024. ASKAP observed the field for two hours on both 2026-01-18 and 2026-01-22 (FLASH survey, 0.71–1.0 GHz, SB81200 and SB81337), and the images are public. They need a CASDA login, so we have not measured them. For the same reason we did not repeat the entry's ASKAP photometry.

## Size, energy and speed

These numbers assume synchrotron self-absorption, a sphere, and equal energy fractions of 0.1 in electrons and magnetic field.

| Assumed peak | Radius (cm) | Energy (erg) | Electron density (cm⁻³) | Speed from the flare | Launched 600 d later | 821 d later |
|---|---|---|---|---|---|---|
| 4.4 GHz, 5.5 mJy (fits the slope) | 1.3 × 10¹⁷ | 2.5 × 10⁵⁰ | 690 | 0.05c | 0.12c | 0.25c |
| 7 GHz, 9 mJy | 1.0 × 10¹⁷ | 2.9 × 10⁵⁰ | 1,600 | 0.04c | 0.10c | 0.20c |
| 10 GHz, 14 mJy | 0.9 × 10¹⁷ | 3.4 × 10⁵⁰ | 2,900 | 0.04c | 0.09c | 0.17c |
| 20 GHz, 28 mJy | 0.6 × 10¹⁷ | 3.9 × 10⁵⁰ | 10,000 | 0.02c | 0.06c | 0.12c |

The density counts the radiating electrons only. Lowering the magnetic fraction to 0.001 raises the energy to 1.6 × 10⁵¹ erg and shrinks the radius by 20%. An outflow filling a tenth of the sky area is about three times larger and faster.

No case needs a relativistic jet pointed near us. An outflow launched at the flare is fast enough, so the late detection does not by itself prove a late launch. Between January 2022 and the marginal ASKAP signal of December 2023 there are only shallow 0.9 GHz images, so the start of the rise is poorly known.

## Before the flare

LoTSS observed the position in late 2016. The 144 MHz map has 0.18 ± 0.09 mJy/beam there, which is no detection. Star formation at the published rate of 0.5 solar masses per year would give a few tenths of a mJy. The galaxy therefore had no strong old radio lobes. This does not rule out a weak, compact nucleus.

## Other wavelengths

- **Infrared (WISE, 2014–2024).** W1 after the flare is 4 ± 3% above the earlier level. Late epochs are limited to 15% (3σ), or 5 × 10⁴¹ erg/s. There is no usable epoch between January 2022 and July 2023, so an echo in that window would be missed.
- **Optical.** ATLAS (October 2015 to December 2026) shows one flare, the 2021 one, which peaked near 170 µJy in the o band. Outside it no 20-day average is more than 17 µJy above the median, before or after. Season averages, taken against a blank position, stay within about 7 µJy, or 12 µJy in the sparse first season. ZTF catalogue photometry shows the host steady from 2018 to mid-2021. It is 3.8 ± 0.9% brighter in g in 2022 and 2.6 ± 0.9% in 2024, a small excess like the one in [Pandey et al. (2026)](https://arxiv.org/abs/2608.06462). There is no second optical flare at the time of the radio detection.
- **Ultraviolet (Swift, June–December 2024).** We compared Swift with pre-flare GALEX. A first check with a few bright sources suggested an excess of 0.6 mag. With 16 sources of similar colour the scatter is larger and the excess is 0.2 ± 0.4 mag, so we claim nothing.
- **X-rays (Swift).** All 2024 visits together (7.6 ks) have 7 counts within 30″ where 2.3 are expected, a chance probability of 1%. The 2021–22 rate is not clearly different (8% chance). The 3σ limit for 2024 is about 1.4 × 10⁴² erg/s. The counts are worth a deeper look, not a detection.

## What it is

Our best guess is an outflow from the 2021 event that ran into gas around the black hole. The radio source is new, compact and self-absorbed, and its energy and speed are like those of other tidal disruption events with late radio emission.

The main alternative is a young jet from the active nucleus. The narrow lines in the published host spectrum already point to a weak one. Young jets have the same kind of spectrum, and our data cannot separate the two. The infrared and optical records show no sign of a new, lasting accretion episode, but a radio jet need not show one. Our rough odds, as judgment and not a calculation: 75% tidal disruption outflow, 20% nuclear jet, 5% something else, such as an interacting supernova.

One observation over 1–20 GHz would find the peak. A repeat some months later would show whether the peak moves to lower frequency, as an expanding outflow requires. The 2026 ASKAP images can already show whether the low-frequency flux kept rising.

We did not run a MOSFiT fit of the optical flare. The disruption time is already well set by the published rise, and a fit would not separate the two radio explanations.

Claude (Anthropic) did the analysis and drafting for James Guillochon.
