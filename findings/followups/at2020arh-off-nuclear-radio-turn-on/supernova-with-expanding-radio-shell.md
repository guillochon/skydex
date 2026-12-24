---
parent: at2020arh-off-nuclear-radio-turn-on
id: supernova-with-expanding-radio-shell
title: "AT 2020arh looks like a stripped-envelope supernova whose blast wave is ploughing into dense gas"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "The 2020 flash cooled like a supernova, not a tidal disruption. The radio spectrum is self-absorbed within each single date, and one shell expanding since the flash fits all the radio data."
evidence:
  - label: "Radio slope within one date"
    value: "+2.3 ± 0.3 across 2–4 GHz on 2021-11-07 and +0.8 ± 0.2 on 2024-06-28; field sources average −0.9"
  - label: "Radio model"
    value: "One self-absorbed source, launched at the optical flash, fits 17 measurements with χ² = 8.1"
  - label: "Size and speed in June 2024"
    value: "Radius (1.4–2.2) × 10¹⁷ cm, mean speed about 0.035–0.055c, if z = 0.06"
  - label: "Optical flash"
    value: "Blackbody temperature fell from about 8,600 K to 4,600 K in 17 days; peak absolute magnitude about −18.6 in r"
  - label: "Best template"
    value: "Type Ic SN 2004fe: χ² = 28 for 22 degrees of freedom; normal Type Ia: 53–58"
  - label: "Position"
    value: "Radio and optical agree to 0.08″ ± 0.15″; chance of an unrelated radio source within 0.3″ is about 2 × 10⁻⁶"
images:
  figure: findings/followups/at2020arh-off-nuclear-radio-turn-on/assets/supernova-with-expanding-radio-shell/figure.webp
  figure_caption: "Left: radio fluxes with the best expanding-source model, launched at the optical transient. Middle: slope measured inside the VLASS band on each date. Right: ZTF difference fluxes with a scaled Type Ic supernova. Error bars are 1σ. ASKAP fluxes are the entry's."
reproduce:
  command: "Follow code/supernova-with-expanding-radio-shell/README.md in an empty work folder; the tables there hold the measured values"
  data_inputs: "VLASS single-epoch and quick-look images (CADC), ASKAP fluxes from the entry, RACS-mid catalogue (CASDA), ZTF difference images (IRSA) and two ALeRCE alert magnitudes, NEOWISE, SDSS DR18, Legacy Surveys DR10, DESI DR1, LoTSS DR3. Raw data are not committed."
  files:
    - path: findings/followups/at2020arh-off-nuclear-radio-turn-on/code/supernova-with-expanding-radio-shell/README.md
      label: "Run order, tables and notes"
    - path: findings/followups/at2020arh-off-nuclear-radio-turn-on/code/supernova-with-expanding-radio-shell/vlass.csv
      label: "VLASS fluxes, field scale and slopes"
    - path: findings/followups/at2020arh-off-nuclear-radio-turn-on/code/supernova-with-expanding-radio-shell/joint.py
      label: "Joint fit of all radio data"
    - path: findings/followups/at2020arh-off-nuclear-radio-turn-on/code/supernova-with-expanding-radio-shell/joint.json
      label: "Fit results and equipartition values"
    - path: findings/followups/at2020arh-off-nuclear-radio-turn-on/code/supernova-with-expanding-radio-shell/ztf_diff.csv
      label: "ZTF difference photometry"
    - path: findings/followups/at2020arh-off-nuclear-radio-turn-on/code/supernova-with-expanding-radio-shell/template_fits.csv
      label: "Supernova template fits"
---

## Verdict

The entry left three options: a supernova hitting dense gas, a star torn apart by an off-center black hole (a TDE), or an unrelated active nucleus. The data favor the supernova. As a judgment, not a calculation: about 85–90% supernova, 5–10% TDE, and under 5% anything else. There is still no spectrum of the transient or its galaxy.

## The radio spectrum is inverted on a single date

The entry compared fluxes taken about 280 days apart, so a fading source could have looked inverted. The VLASS images also carry the slope between 2 and 4 GHz on each date:

| Date | 3 GHz flux density | Slope inside 2–4 GHz |
|---|---|---|
| 2019-04-21 | 0.11 ± 0.13 mJy | not detected |
| 2021-11-07 | 2.25 ± 0.12 mJy | +2.3 ± 0.3 |
| 2024-06-28 | 7.06 ± 0.14 mJy | +0.8 ± 0.1 (± 0.2 with systematics) |

The first slope is close to the +2.5 of a fully self-absorbed source. The second shows the turnover coming down into the band. Field sources in the same images average −0.9. For six of them the RACS catalogue gives an independent slope; the VLASS values scatter around those by 0.3 and read 0.2 too low, so the inversion is not produced by the images. The flux scale moved by 3–5% between dates. Our 2024 flux is 4% above the entry's, which used the brightest pixel.

## One expanding source fits all the radio data

We fitted a uniform self-absorbed source whose radius grows as a power of time. The data are the three VLASS fluxes, the two slopes and the entry's twelve ASKAP fluxes.

- With the launch fixed at the optical flash, χ² is 8.1 for 17 measurements and 5 free parameters. The model also gives the ASKAP detections of 2025 and 2026.
- The spectral peak in June 2024 was 7.3 ± 0.4 mJy at 3.7 ± 0.2 GHz. The luminosity at 3 GHz is about 5.4 × 10²⁹ erg/s/Hz at z = 0.06 (3.5–7.9 × 10²⁹ for z = 0.048–0.072).
- The radius grows as time to the power 0.60 ± 0.13, so the shell is slowing down.
- With the launch date free, it falls between 2017.7 and 2020.6 (95%). A launch more than about six months after the flash has a probability of 4%. This assumes the radius grows at least as fast as time to the power 0.4. A sudden collision could break that.

Many TDEs are thought to launch their radio outflows [500–2000 days late](https://doi.org/10.3847/1538-4357/ad5541). That is not what this source prefers.

**Size and energy.** For z = 0.06 and energy fractions of 0.1 in electrons and field, the radius in June 2024 was (1.4–2.2) × 10¹⁷ cm; the range covers two standard methods. The mean speed is 0.035–0.055c, or 10,000–16,000 km/s, typical of supernova ejecta. The energy in the shocked gas is (0.4–5) × 10⁵⁰ erg. The implied gas density is about 10⁴ particles per cm³, or a few tenths of a solar mass inside that radius. Density and mass are uncertain by several times.

## The optical flash was a supernova

We remeasured the flash on ZTF difference images, with blank positions for the noise.

- **Rise.** Nothing on 2020-01-14 (−0.9 ± 2.5 µJy in g), then 46–52 µJy ten days later. The brightest points are 99 ± 6 µJy in g on February 2 and 135 ± 13 µJy in r on February 6. No earlier activity shows in 58 g-band and 58 r-band images going back to the end of 2018.
- **Since then.** Nothing. We measured 175 of the deepest ZTF images since mid-2020. No season differs from the one before the flash by more than about 2 µJy (absolute magnitude about −14). An active nucleus that flickers, or a bright TDE plateau, would show.
- **Brightness.** About −18.6 in r at z = 0.06 (−18.1 to −19.1 for z = 0.048–0.072), without correction for dust in the galaxy.
- **Color.** g−r went from 0.12 ± 0.14 on January 27 to 0.98 ± 0.18 on February 13. As a blackbody that is a drop from about 8,600 K to 4,600 K. TDEs usually stay hot and blue for months.
- **Templates.** We tried 22 stripped-envelope supernovae (Types Ib and Ic, which have lost their hydrogen) and two Type Ia models. The Type Ic SN 2004fe fits best (χ² = 28 for 22 degrees of freedom at z = 0.06), then the Type Ib SN 2006jo and SN 2007Y with 32 each. The Type Ia models give 53 and 58. Most of the other stripped-envelope templates fade too slowly and fit worse than that, so this was a fast one. The subtype is not secure without a spectrum.

## Position and galaxy

- The optical position is 0.06″ west and 0.05″ north of the radio one, with errors of 0.04–0.05″. Twelve field sources show VLASS off by up to 0.13″ here, so the real uncertainty is about 0.15″.
- VLASS has about 76 sources per square degree above 1 mJy here. The chance of one within 0.3″ of the flash is about 2 × 10⁻⁶; within 2.2″ of the galaxy center it is 9 × 10⁻⁵.
- The offset from the galaxy center is 2.1″, about one half-light radius, inside a smooth, blue, star-forming disk. That is an ordinary place for a supernova.
- The faint r = 21.5 patch lies beside the disk and has nearly the same color (g−r = 0.47, galaxy 0.45). It could be outer disk light. A random galaxy that bright falls this close about 1% of the time.
- We found no redshift in SDSS, DESI DR1 or NED.

**No infrared echo.** Catalogued WISE detections show no rise after 2020. From 2020.4 to 2021.9 the 3.4 µm flux stayed within 7% of its average, with errors of about 5%. Faint echoes below about 20 µJy would be missed.

**No older radio source.** LoTSS DR3 lists nothing within 60″ at 144 MHz.

## How unusual is it?

The broad-lined Type Ic supernova [PTF11qcj](https://doi.org/10.3847/1538-4357/aaf64d), as radio-luminous as SN 1998bw, reached about 10²⁹ erg/s/Hz. AT 2020arh is roughly 3–8 times brighter, depending on redshift. Recent [models of supernovae hitting gas lost by a binary star](https://doi.org/10.3847/1538-4357/ae113c) reach about 10²⁹. This would be an extreme case, or extra power comes from a central engine. If the galaxy is closer than its photometric redshift suggests, the excess shrinks.

## What is left

- A spectrum of the galaxy, for the distance. Every luminosity, size and speed here depends on it.
- A radio spectrum from 1 to 20 GHz on one date. The model predicts a peak still falling below 3.7 GHz and a falling spectrum above it.
- A late optical spectrum. Broad hydrogen or oxygen lines would confirm a supernova hitting gas.
- We could not open the ASKAP images (they need a login), so those fluxes are the entry's.

Claude did the analysis and drafting.
