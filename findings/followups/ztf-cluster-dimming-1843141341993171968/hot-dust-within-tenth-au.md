---
parent: ztf-cluster-dimming-1843141341993171968
id: hot-dust-within-tenth-au
title: The 2020 infrared flash is real and came from roughly 1,000 K dust very close to the star, and the fade was a run of day-scale jumps
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: NEOWISE exposures, field stars and WISE images confirm the infrared excess on the star. Its colour needs hot dust within about 0.1 AU, so the 60-day fade spans several orbits of clumpy dust, not one passing cloud.
reproduce:
  command: python3 findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/analyze.py
  files:
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/analyze.py
      label: Recomputes the headline numbers from the tables
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/period_test.py
      label: Test for a repeating period inside the event, with simulated random light curves
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/grain_model.py
      label: Dust colour, temperature, distance and period for a range of grain sizes
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/wise_localise.py
      label: Position of the excess on WISE coadds (method record; needs downloads)
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/ztf_epochs.csv
      label: ZTF epochs of the star and its 11.7 arcsec neighbour
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/neowise_target_exposures.csv
      label: NEOWISE single exposures of the star
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/neowise_visit_relative_flux.csv
      label: NEOWISE visit fluxes of the star and 67 field stars
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/spherex_vs_catwise.csv
      label: SPHEREx 2025-26 fluxes against CatWISE
    - path: findings/followups/ztf-cluster-dimming-1843141341993171968/code/hot-dust-within-tenth-au/gaia_dr4_g_epochs.csv
      label: Gaia DR4 G epochs
  data_inputs: "ZTF light curves and images (IRSA), NEOWISE single exposures, CatWISE2020, SPHEREx QR3 and DR1 level 2 (IRSA), time-resolved unWISE coadds, Gaia DR3 and DR4, Pan-STARRS DR2, ALeRCE. Accessed 2026-12-24 UTC."
images:
  figure: findings/followups/ztf-cluster-dimming-1843141341993171968/assets/hot-dust-within-tenth-au/figure.webp
  figure_caption: "Top: ZTF r and g during the event, with the neighbour on the same nights. Bottom left: NEOWISE flux per visit against 67 field stars. Bottom right: WISE W2 images, showing the excess on the star."
evidence:
  - label: Infrared excess
    value: W1 +23%, W2 +55% (field-star corrected); no other star-visit in 1,407 reaches either level
  - label: Position of the excess
    value: 0.2-0.3 arcsec from the star; the neighbour is 11.7 arcsec away
  - label: Dust temperature
    value: about 990 K (870-1140) if the dust did not dim the star at 3-5 um; up to about 1,600 K if it did
  - label: Dust distance
    value: about 0.01-0.14 AU over the grain models tried, orbits of 0.3-23 days
  - label: Jumps in the fade
    value: up to 0.36 mag in 3 days; extra scatter of 0.05 mag within hours
  - label: Repeating period
    value: 2.1-2.2 days (or 1.9-day alias), chance about 5%, not established
  - label: Since the event
    value: no confirmed repeat; no W1/W2 excess in 2021-24, none in SPHEREx 2025-26
---

Claude (Anthropic) did this analysis and drafted this text for James Guillochon. Nothing here has been checked by a second person.

## Findings

- **The infrared brightening is real and is on the star.** We compared the star with 67 field stars of similar infrared brightness in all 21 NEOWISE visits (2014-2024). In October 2020 it was brighter by 23% in W1 and 55% in W2. The largest rise of any field star in any visit was 9% in W1 and 35% in W2. On the time-resolved WISE images the excess lies 0.27" (W1) and 0.20" (W2) from the Gaia position. The same excess added to about 30 similar field stars is recovered within 0.4-0.6" 95% of the time, so the neighbour 11.7" away is ruled out.
- **It was gone by the next visit.** In May 2021 W1 and W2 were at +4% and -4%, with visit scatter of 2% and 4%. The visit before, in May 2020, was normal in W1 (+2%) and slightly high in W2 (+9%, about 2 sigma), so a weak early glow is possible but not shown. SPHEREx fluxes from the end of April 2025 to November 2026, compared with CatWISE and 22 field stars, are normal: 1.02 +/- 0.03 at 3.0-3.7 um and 0.97 +/- 0.06 at 4.2-5.0 um.
- **The fade was not smooth.** The parent entry describes a 50-day fade and a 10-day recovery. That is the outline only. Inside it the star jumped by up to 0.36 mag in 3 days (MJD 59164 to 59167). It also changed within hours: 17 same-night g and r pairs need 0.05 mag of extra scatter per epoch (without it, chi-square is 79 for 17 pairs). The neighbour stayed within 0.033 mag on the same nights. Ten-day means in r deepen steadily, from 0.18 to 0.58 mag, before the quick recovery.
- **The dust was hot, so it was close.** The added light is 208 +/- 26 uJy in W1 and 269 +/- 21 uJy in W2. If the dust did not dim the star at these wavelengths, that is a black body of 990 K (870-1140 K). Dark grains that hot sit near 0.024 AU, where an orbit takes 1.8 days (1.1-2.6). If the dust dimmed the star equally at all wavelengths, the temperature is about 1,600 K and the distance about 0.01 AU.
- **Grain size matters for the distance.** The colour, dg/dr = 1.16 +/- 0.06, fits silicate grains of about 0.15 um or carbon grains a little under 0.1 um. Large grey grains alone give 1.0. A mix of opaque clumps and fine dust also works. Small grains stay hot farther out, at about 0.09 AU (12 days) for silicate and 0.13 AU (23 days) for carbon. The optical constants are approximate.
- **So the 60 days is not one cloud crossing the star.** The event lasted about two orbits or more in every case we tried, and usually many. Dust was supplied, or stayed clumpy, for about 50 days and then cleared in about 10.
- **The amounts fit together.** The dust gave off about 3% of the star's light for the 990 K case, up to about 8% at 1,600 K. It blocked about 30% of the visible light at that time. A thin edge-on band about as tall as the star would do both. The glowing area needs at least about 2e19 g in 1 um grains, a rocky body about 20 km across. This is a lower limit: larger or hidden grains add mass.
- **A repeating period is suggested, not shown.** After removing the slow trend, the best period is 2.12-2.16 days, or its one-day alias near 1.9 days. Random light curves with the same jumpiness do as well about 5% of the time. It matches the dark-grain orbit, but we noticed that match after seeing both numbers.
- **The star's rotation is probably 12.8 days.** A 12.79-day signal appears in both bands outside the event (0.009 mag in g, 0.006 mag in r), keeps a similar phase over eight seasons, and is absent in the neighbour. A 2-day dust period would therefore not be dust carried round with the star's spin.
- **No confirmed earlier or later fade.** Gaia DR4 (87 transits, 2014.8-2020.05) never goes more than 0.02 mag faint. Good Pan-STARRS points (2009-2014) are steady. ZTF r shows nothing else over 0.1 mag to October 2025, and no later alert is listed for this object. One g point on 14 December 2024 (MJD 60658.14) reads 0.22 mag faint. In the image the star does look faint, but 2 of 31 similar stars scatter as much in that shallow exposure, and points two to three days either side are normal. We do not count it as a repeat.

## What it probably is

These are judgments, not computed probabilities.

- **Dust orbiting close to the star: about 97%.** The dimming and the infrared glow came together, and hot dust explains both.
- **Origin: a break-up or collision of rocky bodies in a tight orbit, about 60%.** The star shows no lasting infrared excess, and the dust came and went within months. Compared with the collision proposed for ASASSN-21qj ([Kenworthy et al. 2023](https://doi.org/10.1038/s41586-023-06573-9)), where the infrared rise came about 2.5 years before the fade, here the two overlap.
- **A late burst from a thin leftover inner disk, like a young "dipper" star: about 25%.** This is unusual at about 120 million years and with no excess at other times, but the day-scale jumps look similar.
- **Something else that feeds or carries dust, such as an unseen companion: about 12%.**
- **An eclipse by a disk or ring round a companion: under 2%.** Such a disk would not add infrared light only during the eclipse, and would not usually give day-scale jumps in both directions.
- **An unrelated background event: under 1%.**

**Prediction.** If bodies are still breaking up there, another fade should again be jumpy, with W1 and W2 rising within weeks. The band covers only a small part of the star's sky, so most such events would show as infrared flashes with no fade. Searching NEOWISE for months-long W1 and W2 flashes in stars of this age is a direct test.

## Limits

- The infrared rests on one visit (15 exposures over 4 days), 14 to 18 days after the fade began. We do not know when the glow started or peaked.
- The temperature uses two bands, and the visible dimming during that visit was itself changing between about 0.3 and 0.5 mag.
- The 5% chance of a random period depends on the noise model used.
- The 12.8-day rotation was not confirmed with TESS, where the brighter neighbour falls in the same pixels.
- ATLAS photometry was requested, but the queue was too long, so the request was withdrawn. The PTF light-curve table has no entry for the star. ASAS-SN and plates were not searched, because the star is too faint for them.
- We did not search for a spectrum. One would test youth and gas falling onto the star.
