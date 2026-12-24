---
parent: mct-0413-4029
id: sudden-drops-slow-recoveries
title: The fades are sudden drops with slow recoveries, they repeat, and other hot white dwarfs do the same
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: PG 1526+014 also faded by 0.09 mag between 1999 and 2000, and its 2022 drop took under 8 days. MCT 0413-4029 has only partly recovered. A blind search finds the same pattern in other hot white dwarfs, at many dates, so 2016 is not special.
reproduce:
  command: cd findings/followups/mct-0413-4029/code/sudden-drops-slow-recoveries && python3 pop.py
  files:
    - path: findings/followups/mct-0413-4029/code/sudden-drops-slow-recoveries/README.md
      label: What every file holds
    - path: findings/followups/mct-0413-4029/code/sudden-drops-slow-recoveries/pop.py
      label: Rate of drops against temperature
    - path: findings/followups/mct-0413-4029/code/sudden-drops-slow-recoveries/saw.csv
      label: Largest drop and rise of each ZTF white dwarf
    - path: findings/followups/mct-0413-4029/code/sudden-drops-slow-recoveries/events.csv
      label: Dates, depths and band ratios of the ZTF drops
  data_inputs: "Gaia DR4 epoch photometry, ZTF (SNAD service), SDSS DR16, SkyMapper DR4, DECam, ASAS-SN Sky Patrol V3, TESS, NEOWISE, SPARCL spectra"
images:
  figure: findings/followups/mct-0413-4029/assets/sudden-drops-slow-recoveries/figure.webp
  figure_caption: "Left: five hot white dwarfs that drop fast and recover slowly. Top right: MCT 0413-4029 to 2026. Bottom right: largest sudden drop against largest sudden rise in the blind ZTF sample."
evidence:
  - label: Earlier fade
    value: "PG 1526+014, SDSS, March 1999 to February 2000: g +0.097, r +0.081; 0 of 39 (g) and 0 of 85 (r) field stars change as much"
  - label: Recovery
    value: "MCT 0413-4029 is 0.03-0.08 mag below its pre-fade level in every ASAS-SN season from 2020 to 2026"
  - label: Blind ZTF search
    value: "Drops of 0.04 mag or more: 5 of 326 white dwarfs at 35,000 K or hotter, 1 of 920 cooler ones; no sudden rises of that size"
  - label: Colour
    value: "Close to grey. Ordinary dust (g/r 1.28-1.45) does not fit the four deepest ZTF cases (g/r 0.85-1.00)"
---

**In short.** The fades are real. They look like sudden drops followed by recoveries over years, and they repeat. Several other hot white dwarfs behave the same way. The cause is still unknown.

Claude (Anthropic) did the analysis and the drafting for James Guillochon. Magnitudes are "fainter by".

## The three stars

**PG 1526+014.** SDSS imaged it twice in March 1999 and again in February and April 2000. By 2000 it was fainter by 0.097 (g), 0.081 (r) and 0.070 (i) mag, after removing the median change of field stars. The 2022 drop happened between 2022.302 and 2022.324 in ZTF, so within 8 days. The drops in 2016 and 2022 are both followed by recoveries lasting years. The three drops are not evenly spaced.

**MCT 0413-4029.** I fitted the star and its M dwarf together in DECam images. The star fades in g, r, i and z, and also fades relative to the M dwarf, so the M dwarf is not the cause. SkyMapper has it 0.087 ± 0.013 fainter (g) in December 2019 and about 0.06 fainter (u, v) in October 2020. ASAS-SN has it 0.03 to 0.08 fainter in every season to 2026, against hot white dwarfs measured the same way. Ten of the 11 stay within about 0.04. One drifts by 0.3 mag, and the medians used here are not affected by it. A second drop in mid-2022 is possible but not established.

**WD J001303.61-751841.87.** DECam gives +0.10 (g) and +0.12 (r) in August 2016, as in the parent entry. SkyMapper (2018-2021) and DECam (2018-2024) show no later fade. It is the odd one out: about 20,000 K, with one dip that ended within eight months.

## Is 2016 special?

No. I searched Gaia DR4 light curves of 216 hot white dwarfs that are flagged variable or have large scatter. Six quiet ones have a clean drop of 0.05 mag or more, at about 2015.0, 2015.2, 2016.05, 2016.25, 2018.5 and 2018.9. ZTF sees the same behaviour in 2019-2025. A shared Gaia fault does not explain this.

## Other stars that do this

I searched ZTF for 1,322 white dwarfs above 18,000 K, of which 1,246 are quiet. The rule was a drop of at least 0.04 mag in both g and r, at least twice as large as any sudden rise.

| Star | Drops | Note |
|---|---|---|
| Ton 1285 (ZTF J1046+2021) | 2015, 2020.5-2020.8, 2023.5-2023.8 | van Roestel et al. 2026 |
| WD J0115+4014 | 2019.41 | van Roestel et al. 2026 |
| WD J0617+3758 | 2014.8-2015.2, 2021.9-2022.1, 2025.2-2025.3 | |
| WD J0321+6532 | 2025.1 | still faint in late 2025 |
| PG 1526+014 | 2022.31 | this entry |

These are 5 of 326 stars at 35,000 K or hotter. One of 920 cooler stars also passes, but it fades from a brighter state and does not recover (p = 0.006). I set the rule and the temperature cut after seeing the first curves, so treat p as a guide. No ZTF star shows the mirror image, a sudden rise with a slow fade. The Gaia sample has one candidate for it (Gaia DR4 390019142564195840, 21,000 K, early 2015), which I did not check further. In a test with artificial 0.07 mag events, the search recovered 62% of drops and 65% of mirror images.

[KUV 21168+7338](https://skydex.org/kuv-21168-7338) and [PHL 1494](https://skydex.org/phl-1494), found by the same discoverer, look like members too. van Roestel et al. (arXiv:2609.08923) first described hot irregular variables of this kind. What is added here is the common shape, the repeats and the blind rate.

## What could cause it

- **Ordinary dust:** unlikely. It would dim g by 1.28 to 1.45 times as much as r. The four deepest ZTF cases give 0.85 to 1.00 (errors 0.04 to 0.05). KUV 21168+7338, a shallower case, gives 1.39 ± 0.10 and is an exception. van Roestel et al. report reddening in their stars, which I do not see in the two I measured.
- **Large grains or solid debris:** possible. It would be grey, but it must cover a tenth of the star within days and clear over years. The CatWISE W1 magnitude of PG 1526+014 (17.77 ± 0.10) is close to a simple extrapolation of the starlight (about 17.8).
- **A cooler surface:** possible. At these temperatures it predicts g/r near 1.07, too close to grey to exclude. The cores of the hydrogen lines of PG 1526+014 are alike in 2000 (faint) and 2021 (bright).
- **Spots or a short period:** not supported. TESS shows no period from minutes to days above about 0.35% for the two southern stars. For PG 1526+014 the limit is only about 1.4%.
- **Accretion:** no sign. He II 4686 is not detected in any of five spectra from 2000 to 2021, and the hydrogen line cores are not filled in.

My judgment, not a calculation: about even odds between large-grain debris and a change in the star's own surface.

## Not settled

- ATLAS was requested but did not run in time. CRTS could not be reached.
- TESS cannot give the brightness level of MCT 0413-4029: its comparison stars scatter too much between sectors.
- An ultraviolet measurement during a fade would separate the two leading ideas. A cooler surface dims far more in the ultraviolet, and large grains do not. WD J0321+6532 is a good target if it is still faint.
