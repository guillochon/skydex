---
parent: gaia-dr4-unlisted-transients
id: luminous-type-ii-host-near-z005
title: "AT 2015gb: Gaia's own spectra and SPHEREx put it near z = 0.05, a luminous supernova and not a superluminous one"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-24"
summary: "Two independent redshift tests, one on the host galaxy and one on the transient, agree on z = 0.05 and reject 0.172. AT 2015gb was most likely a luminous type II supernova that kept hitting old gas for years."
evidence:
  - label: "Host redshift (SPHEREx + optical)"
    value: "0.048 (0.030–0.063 at Δχ² < 4); z = 0.172 is worse by Δχ² = 148"
  - label: "Transient redshift (Gaia BP/RP)"
    value: "0.054–0.060 (0.042–0.066 at Δχ² < 9); z = 0.172 is worse by 34"
  - label: "Controls"
    value: "Host method: 11 of 11 galaxies within 0.012. Gaia method: 54 of 57 supernovae within 0.012"
  - label: "Brightness at z = 0.05"
    value: "M_G = −19.2 on day 12 (−18.7 to −19.6 for z = 0.04–0.06); the true peak was not seen"
  - label: "Infrared"
    value: "(5–7) × 10⁴¹ erg/s for about 5 years, then fading; about 1.1 × 10⁵⁰ erg in total"
  - label: "Type"
    value: "Type II favored, not proven; no strong narrow H-alpha"
images:
  figure: findings/followups/gaia-dr4-unlisted-transients/assets/luminous-type-ii-host-near-z005/figure.webp
  figure_caption: "Top left: host galaxy spectrum from SPHEREx (binned) with the best galaxy models. Top right: fit quality against redshift for the host and for the transient. Bottom left: the Gaia method on 57 supernovae of known redshift. Bottom right: WISE difference fluxes. Error bars are 1σ."
reproduce:
  command: "python findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/figure.py figure.webp"
  data_inputs: "Gaia DR4 epoch BP/RP spectra and photometry; SPHEREx quick-release images (IRSA); WISE and NEOWISE single exposures; DECam images (NOIRLab); Legacy Surveys DR10; SDSS; ZTF Bright Transient Survey; Open Supernova Catalog spectra. Raw data are not committed."
  files:
    - path: findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/README.md
      label: "Guide to the tables and scripts"
    - path: findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/figure.py
      label: "Redraws the figure"
    - path: findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/redshift_curves.csv
      label: "Fit quality against redshift"
    - path: findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/gaia_controls.csv
      label: "Known supernovae through the Gaia method"
    - path: findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/spherex_controls.csv
      label: "Known galaxies through the host method"
    - path: findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/wise_lc.csv
      label: "WISE difference fluxes"
    - path: findings/followups/gaia-dr4-unlisted-transients/code/luminous-type-ii-host-near-z005/dust_fits.csv
      label: "Dust fits by epoch"
---

## Verdict

The entry left two readings of its lead object, Gaia DR4 6454113708651731456 (AT 2015gb). It was either an interacting type II supernova at z ≈ 0.037 (about 85%) or a superluminous one at z = 0.172 (about 15%). New data favor the nearer one, at z = 0.05 ± 0.01. The odds below are judgment:

- Luminous type II supernova hitting gas shed earlier by its star: about 90%.
- Another kind of supernova near the same distance: about 6%.
- Tidal disruption or something else: about 2–3%.
- Superluminous supernova at z = 0.172: about 1–2%.

An ordinary spectrum of the galaxy is still missing and would settle the redshift.

## The host galaxy is near z = 0.05

The 0.172 comes from [the ENACS survey of 1998](https://doi.org/10.1051/aas:1998399). Its catalog lists only one emission line for this galaxy and no absorption redshift, so the line could be misidentified.

SPHEREx has since observed the galaxy in hundreds of narrow bands from 0.75 to 5 µm. We measured it in 376 usable points, fitting the nearby star at the same time, and compared it with galaxy models.

- Best redshift 0.048, with χ² = 424 for 380 points. The range is 0.030–0.063 for Δχ² < 4 and 0.018–0.069 for Δχ² < 9.
- z = 0.172 is worse by Δχ² = 148.
- The result comes from the broad 1.6 µm bump and the drop near 2.3 µm. We saw no clear emission line. The optical colors alone do not decide.

**Controls.** Eleven SDSS galaxies at z = 0.035, 0.07 and 0.17–0.18 went through the same steps. All 11 came out within 0.012 of the truth. With their noise raised to the host's level per point, 10 of 11 stayed within 0.022 and one moved from 0.07 to 0.13. No galaxy near 0.17 came out below 0.148. These distant controls are redder than our host, so they are not perfect twins.

## The transient does have spectra

The entry says that none of its objects has a spectrum. Gaia DR4 contains low-resolution BP/RP spectra of the lead object from all eight transits, on five dates over 161 days. We compared them with 446 spectra of 42 known supernovae. The fits let the broad color shape vary, so only the bumps and dips count.

- The spectra have real structure. Supernova templates beat a smooth spectrum by Δχ² = 45. In 200 simulated smooth spectra the largest gain was 27.
- The best redshift is 0.054–0.060, or 0.042–0.066 for Δχ² < 9. This did not use the host's redshift.
- z = 0.172 is worse by 34, or by 48 when template ages must match the event's age. The largest value in the simulations was 24.
- Type II templates fit best (χ² = 713). Type IIn (718) and hydrogen-poor superluminous templates (714) fit about as well. The other classes tried are worse by 28. **So the spectra fix the redshift better than the type.**
- Type II is favored by the brightness at this distance and by the slow change. SN 2005cs, a type II with slow ejecta, matches the sequence well.
- A spectrum like SN 2010jl, with strong hydrogen emission, is excluded (χ² = 1167). H-alpha at days 106–130 is 53 ± 27 Å in equivalent width, which is not a detection.

**Controls.** We ran the same code on 57 Gaia supernovae with published redshifts of 0.002–0.057. For 54 of them the redshift was right within 0.012. The type was usually right as well. Two failed badly (Gaia19ekx, with almost no signal, and Gaia18dwa, with a poor fit). One was off by 0.023. Among the 10 with a signal as weak as ours (Δχ² of 30–60), 8 were right. No control lay near z = 0.17.

## Light curve

Days count from the first Gaia detection, 2015-12-01. At z = 0.05 the distance is 222 Mpc and the transient lies 9.3 kpc from the galaxy's center in projection.

- **Gaia:** M_G = −19.2 on day 12 and −18.5 on day 106. Gaia did not look in between, so the peak may have been brighter. At z = 0.172 day 12 would be −22.0.
- **DECam:** compared with 2014 images, a fading source is present on day 297 (g = 22.4, r = 22.0). In r an excess of about 2.4 µJy (22.9 mag) stays through 2017 and 2018. It could be H-alpha. The two 2014 r images differ by 1.9 µJy, so we call this excess about 4σ and not proof.
- **Before the explosion:** WISE in 2010 and 2014–15, and DECam in 2014, show nothing.

## The infrared glow

We rebuilt the WISE light curve from about 355 single exposures in each band, by subtracting the images from before the explosion. A ring of positions around the galaxy and blank fields stay near zero.

| Year | W1 (µJy) | W2 (µJy) | Temperature (K) | Radius (10¹⁶ cm) | Luminosity (10⁴¹ erg/s) |
|---|---|---|---|---|---|
| 2017 | 77 ± 9 | 94 ± 17 | 1100 (900–1450) | 2.3 | 5.9 |
| 2019 | 75 ± 10 | 137 ± 20 | 790 (700–930) | 5.1 | 7.4 |
| 2021 | 59 ± 9 | 127 ± 18 | 720 (630–830) | 6.1 | 7.1 |
| 2023–24 | 30 ± 8 | 45 ± 18 | 930 (680–1700) | 2.2 | 3.0 |

These are blackbody values from two bands, so each is rough. Thin graphite dust would be cooler (about 590–860 K) and weigh about 0.001–0.01 solar masses. That is within the range seen in [other supernovae with late infrared light](https://doi.org/10.3847/1538-4357/833/2/231).

- **Not a simple light echo.** A five-year plateau from an echo needs dust about 2.4 × 10¹⁸ cm away. The flash would heat dust there to only about 200–400 K. The measured dust is hotter, so something kept heating it.
- **Collision with old gas fits.** The infrared energy, about 1.1 × 10⁵⁰ erg, is similar to the energy in visible light. The dust radius can be reached by ejecta moving at a few thousand km/s. [Many type IIn supernovae](https://doi.org/10.1088/0004-637x/741/1/7) glow for years in this way.
- **It has faded.** SPHEREx in 2025–26 gives −1 ± 8 µJy at 3.8–4.4 µm. A small excess at 4.4–5 µm also appears at control positions, so it does not count.

A close comparison may be the [luminous type II supernovae with slow ejecta and early gas collisions](https://doi.org/10.1093/mnras/staa1133). A tidal disruption is disfavored by the distance from the galaxy's center and by the supernova-like spectra.

## What was decided after seeing the data

- The adopted error of 0.01 in redshift is judgment, based on the scatter of the controls and the difference between the two tests.
- The age limits for the templates were added after the first fit. The result without them is given first.
- Our first WISE fluxes were too high by factors of 3.6 and 3.1. We fixed the scale with field stars in the Legacy Surveys catalog.
- DECam images with poor seeing or zero points were dropped.
- One of the first SPHEREx control runs used fewer images and gave a larger scatter. The table holds the final run.

## Limits

- Both redshift tests rest on broad features. Neither shows a sharp line.
- The Gaia controls do not include a supernova near z = 0.17.
- SkyMapper DR4 has no images here between 2015-07-31 and mid-2018. Pan-STARRS and ZTF do not reach this far south. We did not query ATLAS, which covers the far south only from 2022, or ASAS-SN, whose limit is close to the brightest Gaia value.
- We did not run MOSFiT. The peak was missed and the light curve is sparse, so it could not separate the readings.

## What would change our mind

One spectrum of the galaxy (r = 17). H-alpha would lie near 6880 Å for z = 0.048 and at 7693 Å for z = 0.172. The galaxy will not fade, so this can still be done.

Claude did the analysis and drafting for James Guillochon.
