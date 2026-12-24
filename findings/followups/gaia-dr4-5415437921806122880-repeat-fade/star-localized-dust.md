---
parent: gaia-dr4-5415437921806122880-repeat-fade
id: star-localized-dust
title: Both fades and the infrared excess come from this star, which now shows 700 K dust and day-long dips
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: Gaia, TESS, SPHEREx and WISE tie both fades and the infrared rise to this one star. SPHEREx measures about 700 K dust during the 2025-26 fade, and TESS resolves that fade into dips lasting about 1-3 days.
images:
  figure: findings/followups/gaia-dr4-5415437921806122880-repeat-fade/assets/star-localized-dust/figure.webp
  figure_caption: "Left: SPHEREx flux over the normal star. Middle: TESS dips, offset for clarity. Right: WISE flux by visit; dotted line marks the 2016 fade."
reproduce:
  command: python3 findings/followups/gaia-dr4-5415437921806122880-repeat-fade/code/star-localized-dust/verify.py
  files:
    - path: findings/followups/gaia-dr4-5415437921806122880-repeat-fade/code/star-localized-dust/verify.py
      label: Recomputes the headline numbers from the tables here
    - path: findings/followups/gaia-dr4-5415437921806122880-repeat-fade/code/star-localized-dust/spx4.py
      label: SPHEREx dust fit (working script; needs the public inputs fetched by the other scripts)
    - path: findings/followups/gaia-dr4-5415437921806122880-repeat-fade/code/star-localized-dust/spherex_ratio.csv
      label: SPHEREx flux ratios by epoch, with controls
    - path: findings/followups/gaia-dr4-5415437921806122880-repeat-fade/code/star-localized-dust/tess_lc.csv
      label: TESS light curves
  data_inputs: "Gaia DR4 epoch photometry; SPHEREx DR1 and QR3 level 2; TESS full-frame cutouts; time-resolved unWISE coadds; ASAS-SN V3 files from the parent finding's repository"
evidence:
  - label: Which star fades
    value: TESS variability is 1.0-1.8 arcsec from the star in 3 sectors and 4.2 arcsec in a fourth; dips reach 16-36%, but all Gaia stars within 10 arcsec add only 1.3%
  - label: Infrared position
    value: WISE W2 excess is 0.56 arcsec from the star; 95% of excesses injected at 16 field stars land within 1.2 arcsec
  - label: Dust now
    value: 702 K (675-733), +66% at 4.6 um (13 control stars, median +2%)
  - label: First fade
    value: Gaia BP/RP dimming ratio 1.41 +- 0.02 at the deepest epoch, 1.89 +- 0.08 two months later
---

## Findings
- **One star causes all of it.** Gaia resolves the star, so the 2016 fade is its own. In TESS the star is quiet in 2019 and 2023. In 2025-26 a variable source appears at its position. The deepest dips remove 16-36% of the star's light, relative to each sector's bright level. The other Gaia stars within 10 arcsec have only 1.3% of its light.
- **The infrared excess is on the star.** We differenced WISE coadds from late 2016-2024 against 2010-2015. The rise is 11% in W1 and 34% in W2, relative to 2010-2015. None of the 15-16 control stars rises as much. The W2 excess rules out the red source 10.7 arcsec away.
- **The dust is there during the second fade.** SPHEREx covered three windows between May 2025 and July 2026. The star is 5-10% faint near 1 um and 73-80% too bright at 4.8 um. Its centroid moves by only about 0.3 arcsec between short and long wavelengths.
- **Dust size.** A blackbody fit gives 702 K and about 0.0105 solar luminosities, or 1.5-2% of the star's light. The emitting area is 0.0032 square AU. One-micron grains covering that area weigh at least 3e20 g, like a rocky body about 60 km across. This is a lower limit.
- **The second fade is many short dips.** TESS shows dips lasting about 1-3 days from March 2025. The first fade also changed fast: 0.11 mag in 10 hours. Large black grains at 700 K would sit near 0.12 AU, with orbits of 15-19 days.
- **Dust reddens the light.** In 2016 the deepest point was nearly grey. The recovery was as red as normal small-grain dust.
- **No sign of youth.** The star sits on the main sequence with no WISE W1-W2 excess before 2016. A 3.2-day signal in Gaia (6 mmag) is absent from TESS sectors 9 and 63, which would have shown it. No spectrum good enough to test lithium or activity was found.

## Interpretation
- Fresh dust from colliding or breaking-up planetary bodies fits best. The excess was absent before 2016 and has lasted at least ten years. This resembles [ASASSN-21qj](https://doi.org/10.1038/s41586-023-06573-9) and Gaia20ehk (Gaia-GIC-1).
- A young star's disk is less likely but not excluded. A blend is ruled out as the main cause.

## Limits
- ASAS-SN shows much deeper g-band dips than TESS or SPHEREx show in red light. Very small grains could do this, but an error in the ASAS-SN depth is possible. We draw no grain size from it.
- The SPHEREx baseline is built from field stars and the star's Gaia brightness, because there is no SPHEREx data before the fade. Faint controls scatter more: one at G=17.5 shows a false +24%.
- TESS positions carry errors of a few arcsec beyond the fit errors. The TESS curves have slow trends removed.
- A 67.6-day peak in ASAS-SN is not significant: random red noise matches it in 4-45% of trials.
- The DECam images from 2025 miss the star. The ATLAS photometry queue was too long to use. DASCH plates are too shallow to test for earlier fades of this depth.

## Next
- An optical spectrum would test lithium, H-alpha and gas. JWST or ground-based 10 um spectra would show whether the dust is fresh silicate or silica.

Claude did the analysis and drafting.
