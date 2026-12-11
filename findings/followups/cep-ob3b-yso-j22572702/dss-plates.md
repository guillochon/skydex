---
parent: cep-ob3b-yso-j22572702
id: dss-plates
title: The Cep OB3b young star was in a bright state on all six DSS plates from 1953 to 1993
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "On the POSS-I, Quick-V and POSS-II plates (four nights, 1953-1993) the star is detected at S/N 14-38 and is 2.3-3.7 mag brighter than its 2018-2019 ZTF minimum, near its 2013 Pan-STARRS1 peak. No plate catches the faint state."
reproduce:
  command: python3 findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/plates.py && python3 findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/make_figure.py
  files:
    - path: findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/plates.py
      label: DSS cutouts, aperture photometry and local PS1 calibration of each plate
    - path: findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/make_figure.py
      label: Cutouts and the 1953-2025 light curve
    - path: findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/plates.json
      label: Full results per plate, with checks
    - path: findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/plates.csv
      label: Plate magnitudes (summary table)
    - path: findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/ps1_detections.csv
      label: The star's Pan-STARRS1 DR2 single-epoch detections
  data_inputs: "STScI Digitized Sky Survey cutouts (POSS-I O/E, Quick V, POSS-II J/F/N); PS1 DR2 mean and detection catalogues (MAST); the parent finding's ZTF DR24 extract"
evidence:
  - label: Plates
    value: "6 DSS plates on 4 nights: POSS-I O and E 1953-10-31, Quick V 1984-08-27, POSS-II J 1989-09-02, F 1991-09-02, N 1993-08-16"
  - label: Plate magnitudes
    value: "g 17.62 ± 0.38, 18.33 ± 0.44, 18.16 ± 0.19; r 16.74 ± 0.38, 16.30 ± 0.26; i 14.94 ± 0.20"
  - label: Versus the ZTF minimum
    value: "2.29-3.68 mag brighter than the faintest ZTF yearly median (g 21.30 and r 19.27 in 2019, i 17.23 in 2018)"
  - label: Versus the PS1 peak
    value: "Within -0.08 to +0.80 mag of the brightest PS1 epochs (g 17.66, r 15.94, i 15.02; 2013)"
---

## Findings

[Original Skydex finding](https://skydex.org/cep-ob3b-yso-j22572702) · The finding reports a 2.1 mag fade of 2MASS J22572702+6241074 in late 2017 and a 2.4 mag rise in ZTF r from 2019 to 2025. We asked which state the star was in on the photographic sky surveys. The Digitized Sky Survey (DSS) has six plates of the field, taken on four nights from 1953 to 1993. The star is detected on all six. On every plate it is bright: 2.3-3.7 mag brighter than the 2018-2019 ZTF minimum, and close to the brightest Pan-STARRS1 (PS1) epochs of 2013.

![The star on the six DSS plates and its light curve from 1953 to 2025](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/cep-ob3b-yso-j22572702/assets/dss-plates/plates_lightcurve.png)

| Plate | Date (UT) | Band | Magnitude | S/N | 5σ limit | Minus ZTF faintest year | Minus ZTF brightest year |
|---|---|---|---|---|---|---|---|
| POSS-I E (103aE) | 1953-10-31 | r | 16.74 ± 0.38 | 15.5 | 18.83 | −2.53 | −0.11 |
| POSS-I O (103aO) | 1953-10-31 | g | 17.62 ± 0.38 | 14.3 | 19.03 | −3.68 | −1.49 |
| Quick V (IIaD) | 1984-08-27 | g | 18.33 ± 0.44 | 20.3 | 20.36 | −2.97 | −0.78 |
| POSS-II J (IIIaJ) | 1989-09-02 | g | 18.16 ± 0.19 | 23.7 | 20.33 | −3.14 | −0.95 |
| POSS-II F (IIIaF) | 1991-09-02 | r | 16.30 ± 0.26 | 30.4 | 19.41 | −2.97 | −0.55 |
| POSS-II N (IVN) | 1993-08-16 | i | 14.94 ± 0.20 | 37.6 | 18.62 | −2.29 | −0.83 |

Negative means brighter on the plate. The ZTF reference values are the parent finding's yearly medians: g 21.30 (2019) and 19.11 (2025), r 19.27 (2019) and 16.85 (2025), i 17.23 (2018) and 15.77 (2023).

- **The plates show only the bright state.** In r the plates sit at or above the 2025 ZTF level (by 0.11 and 0.55 mag). In g and i they are 0.78-1.49 mag brighter than the 2025 level. They match the PS1 peak in late 2013 (g 17.66, r 15.94, i 15.02) to within −0.08 to +0.80 mag.
- **A faint state would have been seen.** At the 2019 minimum (g 21.30, r 19.27) the star would be below the 5σ limit of all three g plates and of the POSS-I E plate, and near the limit of POSS-II F. At the 2018 i level (17.23) it would still be detected on POSS-II N, but 2.3 mag fainter than measured.
- **PS1 also shows large swings.** The star's own PS1 DR2 detections range over g 17.66-20.61, r 15.94-18.71 and i 15.02-17.08 between 2010 and 2013. Large fades and recoveries are therefore not unique to 2017-2025.

## Method

- **Images.** 15 arcmin DSS cutouts from STScI. The `phase2_gsc1` and `phase2_gsc2` products are the Quick-V and POSS-II F plates again, so they are not counted twice.
- **Photometry.** We used a 4 arcsec radius aperture. The background is the clipped median in a 15-25 arcsec annulus.
- **Calibration.** Each plate was calibrated locally against isolated PS1 DR2 point sources within 1.5 mag of the star. These sources have no PS1 neighbour within 7 arcsec less than 2 mag fainter. The fit is linear in instrumental magnitude, plus a linear colour term, clipped at 3σ. O, J and Quick V are tied to PS1 g (colour g−r). E and F are tied to r (r−i), and N to i (i−z). There are 110-164 comparison stars per plate.
- **Errors.** Three terms are added in quadrature:
  - the leave-one-out scatter of the comparison stars, 0.14-0.34 mag;
  - the noise of the star's flux, from the aperture sums at 400 blank positions;
  - the colour-term error.
- **Colour term.** The star's colour changes, so we took it from its own near-simultaneous PS1 detection pairs (within 45 days): g−r = 1.77 ± 0.57 (14 pairs), r−i = 1.38 ± 0.43 (8 pairs), i−z = 0.54 ± 0.20 (4 pairs). Their uncertainty is propagated through each plate's colour term.

## Checks and limits

- **Aperture.** 3 and 6 arcsec apertures give magnitudes within 0.25 mag of the adopted 4 arcsec values on every plate.
- **Colour.** On each plate we also calibrated with a second set of comparison stars, all within 0.5 mag of the star's colour, and no colour term. Every plate has 67-128 such stars. The results are within 0.19 mag of the adopted values: g 17.81, 18.32, 18.24; r 16.66, 16.24; i 14.93. So the result does not depend on extrapolating the colour term. Each plate has 41-116 comparison stars within 0.3 mag of the star's colour or redder.
- **Position.** On five plates the light centroid is 0.13-0.28 arcsec from the star's catalogue position. On POSS-I E it is 2.41 arcsec off, but the comparison stars on that cutout are offset by a median of 2.24 arcsec. That is a shift in the cutout's coordinate solution, not a different source. Gaia DR3 lists no other source within 11.9 arcsec, so no neighbour falls in the aperture.
- **Blend.** The 0.36 arcsec pair in Gaia DR4 is unresolved on the plates, as it is in PS1 and ZTF. All values here are the combined light.
- **Bandpasses.** The photographic bands are not the PS1 bands, and the star is very red. The colour term handles this to within the quoted errors. Treat differences below about 0.4 mag as unresolved.
- **Cadence.** There are only four nights in 40 years, so the plates cannot rule out faint episodes between them. They show that the bright state was the usual one on the nights observed.
- **Other plate archives.** DASCH (Harvard) and APPLAUSE plates reach about 14-17 mag in the blue. The star's brightest plate value here is g = 17.6, so we did not use them.

## Data and reproduction

From the repository root, run `python3 findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/plates.py`, then `make_figure.py` in the same folder. This needs numpy, scipy, astropy, photutils, requests, matplotlib and reproject. The first script downloads the DSS cutouts and the PS1 field catalogue into `dss/` next to the script. That folder is git-ignored, because the DSS images are licensed CC BY-NC-SA 4.0. [STScI DSS cutout service](https://archive.stsci.edu/cgi-bin/dss_form) · [PS1 catalogue API at MAST](https://catalogs.mast.stsci.edu/docs/panstarrs.html)
