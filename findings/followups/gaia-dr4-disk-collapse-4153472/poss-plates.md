---
parent: gaia-dr4-disk-collapse-4153472
id: poss-plates
title: "DSS plates 1954-1997: no dip deeper than 1 mag on the 1954 and 1991 red plates; the star sat 0.3-0.4 mag below its post-2018 level in 1991"
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "Joint-fit photometry on six DSS plates. The 1954 E plate matches the post-2018 level (+0.05 +/- 0.34 mag). The 1991 F and N plates are 0.30 +/- 0.21 and 0.43 +/- 0.16 mag fainter, like PS1 in 2010-14. No plate shows a dip over 1 mag. The blue plates are too noisy."
reproduce:
  command: "cd findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates && python fetch.py && python plates.py && python figure.py"
  files:
    - path: findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/fetch.py
      label: Downloads the DSS cutouts, the PS1 DR2 field catalogue and the Gaia DR4 field
    - path: findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/plates.py
      label: Joint-fit plate photometry, local PS1 calibration, controls and quiescent references
    - path: findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/figure.py
      label: Draws the figure
    - path: findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/plates.csv
      label: Per-plate magnitudes, errors and offsets
    - path: findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/plates.json
      label: Full results, including references and checks
  data_inputs: "STScI DSS cutouts (POSS-I, Quick V, POSS-II), MAST PS1 DR2 mean catalogue, Gaia DR4 (ESA archive), and the parent finding's PS1, Gaia DR4 and ZTF tables"
evidence:
  - label: Plates measured
    value: "POSS-I O and E (1954 Aug 7), Quick V (1984 Aug 27), POSS-II N (1991 Aug 5), F (1991 Aug 7), J (1997 Nov 28)"
  - label: Red plates against the post-2018 level
    value: "E 1954: +0.05 +/- 0.34 mag (r); Quick V 1984: +0.71 +/- 0.31 (r); N 1991: +0.43 +/- 0.16 (i); F 1991: +0.30 +/- 0.21 (r)"
  - label: Neighbour control (6.74 arcsec, non-variable)
    value: "Plate minus PS1: -0.01 (F), +0.03 (N), +0.10 (Quick V), -0.24 (E) mag"
  - label: Blue plates
    value: "O and J: comparison-star scatter 0.79 and 0.68 mag; not usable"
---

## Findings

The question was whether the star was dipping or faint on the old Palomar plates. Gaia DR4 2010421002384153472 (G = 17.83 when quiescent after 2018) appears on six DSS plates from 1954 to 1997. We measured it on each plate. [Original Skydex finding](https://skydex.org/gaia-dr4-disk-collapse-4153472)

| Plate | Date | PS1 band | Plate magnitude | Minus post-2018 level | Comparison stars |
|---|---|---|---|---|---|
| POSS-I O | 1954 Aug 7 | g | 20.05 ± 0.79 | +0.22 ± 0.83 | 150 |
| POSS-I E | 1954 Aug 7 | r | 18.12 ± 0.31 | +0.05 ± 0.34 | 145 |
| Quick V | 1984 Aug 27 | r | 18.77 ± 0.27 | +0.71 ± 0.31 | 140 |
| POSS-II N | 1991 Aug 5 | i | 17.54 ± 0.15 | +0.43 ± 0.16 | 143 |
| POSS-II F | 1991 Aug 7 | r | 18.37 ± 0.15 | +0.30 ± 0.21 | 132 |
| POSS-II J | 1997 Nov 28 | g | 20.73 ± 0.68 | +0.90 ± 0.72 | 147 |

Positive offsets mean fainter. The plate errors are the leave-one-out scatter of the comparison stars. The offset errors also include the error of the quiescent level.

- **1954.** The POSS-I E plate matches the post-2018 level (+0.05 ± 0.34 mag). It rules out a dip deeper than 1 mag on that night at 2.8σ.
- **1991.** The POSS-II F and N plates, two nights apart, are 0.30 ± 0.21 mag (r) and 0.43 ± 0.16 mag (i) fainter than the post-2018 level. Neither night shows a dip deeper than 1 mag. The 1991 values are close to the PS1 levels of 2010-2014: r 18.44-18.59 (+0.37 to +0.53 mag) and i 17.30-17.70 (+0.19 to +0.59 mag). This hints that the star was already partly dimmed in 1991. Neither offset reaches 3σ, though, and both depend on the quiescent level (below).
- **1984.** The Quick V plate gives +0.71 ± 0.31 mag. The plate is in V, the star is very red (PS1 g−r = 1.90), and the signal is weak (fit S/N 11). We treat it as inconclusive.
- **Blue plates.** POSS-I O and POSS-II J are not usable. The star is near g = 20, and the comparison stars scatter by 0.79 and 0.68 mag. The neighbour comes out 0.25 and 0.43 mag too bright on them.

[Figure (PNG)](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/gaia-dr4-disk-collapse-4153472/assets/poss-plates/poss_plates.png): cutouts of each plate, with the plate offsets set beside PS1, Gaia DR4 and ZTF on the same quiescent scale.

## What the plates can and cannot test

- **Dip rate.** In the 2014-2016 dipping era, 38 Gaia DR4 epochs had a median of 0.60 mag below the quiescent G. Of those epochs, 68% were more than 0.3 mag faint, 53% more than 0.5 mag, and 26% more than 1.0 mag.
- **Cadence.** Only three usable red nights exist (1954, and two nights in 1991). A dipping star with that duty cycle would miss a dip deeper than 1 mag on all three with a chance of about 0.4. If the two 1991 nights count as one, the chance is about 0.55. So the absence of a deep dip does not show that the star was quiet.
- **Persistent dimming.** The 0.3-0.4 mag offsets of 1991 test a different thing: the overall level. In 2010-2014, all eight PS1 r and i epochs were 0.19-0.59 mag fainter than the post-2018 level.

## Checks

- **The 6.74 arcsec neighbour.** Gaia DR4 2010421002384152192 is non-variable and 0.65 mag fainter in G. The joint fit recovers its PS1 mean on the POSS-II F and N plates to −0.01 and +0.03 mag, and on Quick V to +0.10 mag. The POSS-I E scan has 1.7 arcsec pixels and 4.3 arcsec images. On it the neighbour comes out 0.24 mag bright, within that plate's 0.31 mag error. No other PS1 source with a measured r or i magnitude lies within 7 arcsec. The nearest catalogued one is r = 21.5, at 7.3 arcsec. Two z-only PS1 entries sit at 2.9 and 4.1 arcsec. The one at 2.9 arcsec has a single detection and is the offset ghost noted in the parent finding.
- **Calibration.** We repeated the calibration with only the comparison stars within 0.5 mag of the target's colour. It changed the F, N and E results by 0.00-0.02 mag. Comparison stars of the target's colour have a mean residual of 0.00 mag on F, N and E. A 3 arcsec aperture without deblending agrees within 0.08 mag on F, N, E and Quick V. Shifting the target's colour by −0.15 mag changes the red-plate results by 0.03-0.10 mag.
- **Quiescent level.** We built this reference two ways. Gaia route: the median Gaia DR4 G after 2018.0 (17.832), converted with a PS1−G colour relation fitted to 289-297 field stars (rms 0.015-0.036 mag) at g−r = 1.80 ± 0.10. ZTF route: the ZTF DR23 medians after 2018.0. The two give r = 18.21 and 17.93, and i = 17.17 and 17.05. We adopt their means, r = 18.07 ± 0.15 and i = 17.11 ± 0.06. The error is half the difference. Even against the fainter Gaia-route values, the 1991 N plate is 0.37 mag faint and the F plate 0.16 mag.

## Limits

- The 1991 F and N plates are two nights apart and count as one epoch.
- The plate bands (103aE, IIIaF, IVN, IIaD) differ from PS1, so each plate is tied to PS1 with a colour term. For a star this red, the colour term adds roughly 0.05-0.1 mag of systematic error. The checks above cover part of it.
- The star is G ≈ 18 in a field at b = −2°. Its blue magnitude, g ≈ 19.6-20.5, is near the limit of the POSS-I O plate. Its g−r colour makes the blue-plate calibration unreliable.
- APPLAUSE plates were not used. The star is fainter than most of their limits.

## Data and reproduction

The DSS cutouts (12 arcmin) come from the [STScI DSS server](https://archive.stsci.edu/cgi-bin/dss_search) and are not committed (CC BY-NC-SA 4.0). The GSC phase-2 products repeat the Quick V and POSS-II F plates and are not counted twice.

Each star is fitted inside a box 9 arcsec in half-width. The model has a sky plane plus one Gaussian per PS1 source down to 3.5 mag fainter, placed at the PS1 positions. The positions are mapped through each plate's WCS, corrected by an affine fit to 39-78 reference stars (rms 0.12-0.23 arcsec). The fit has free amplitudes, one common width and one common small shift. Each plate is calibrated on 132-150 PS1 stars within 5 arcmin and within 1.5 mag of the target, using a linear relation plus a colour term.

Run from `findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/`:

```
uv run --no-project -q --with numpy,astropy,astroquery,requests python fetch.py
uv run --no-project -q --with numpy,scipy,astropy,photutils python plates.py
uv run --no-project -q --with numpy,matplotlib,astropy python figure.py
```

[Per-plate table (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/plates.csv) · [Full results (JSON)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/plates.json) · [Photometry script](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia-dr4-disk-collapse-4153472/code/poss-plates/plates.py)
