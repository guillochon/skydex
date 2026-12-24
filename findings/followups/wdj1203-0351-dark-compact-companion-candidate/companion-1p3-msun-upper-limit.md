---
parent: wdj1203-0351-dark-compact-companion-candidate
id: companion-1p3-msun-upper-limit
title: "DECam 2025-26 images close the orbit: companion near 1.3 solar masses, and a black hole of 3 or more is disfavoured"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "New positions from DECam (2021-2026), VST and VIKING, tied to Gaia stars, fit one 15-year orbit with a dark companion of about 1.35 solar masses (95%: 1.13-1.66). 3 or more is disfavoured at 3.6 sigma, but that limit relies on Pan-STARRS1. White dwarf or neutron star."
evidence:
  - label: Data checked
    value: "51 Gaia DR4 transits; 28 ground epochs: Pan-STARRS1 2010-2014 (6 yearly means), VST ATLAS 2013 (4), VIKING 2016 (2), KiDS 2017-2019 (4), DECam 2021 (2), 2025 (1), 2026 (9)"
  - label: Companion mass (dark)
    value: "1.35 (+0.15/-0.12) solar masses; 95% 1.13-1.66. With a free Pan-STARRS1 frame offset 1.22 (95% 1.05-1.43); without Pan-STARRS1 1.24 (95% 1.07-1.56)"
  - label: Upper limit
    value: "2.4 solar masses at 3 sigma (1.8 with the Pan-STARRS1 frame free). 3 solar masses is worse by 16.2 in chi-squared; 0 of 150 simulated 3 solar-mass systems reached that. Without Pan-STARRS1 there is no 3 sigma upper limit (3 solar masses is worse by 7.5)"
  - label: Orbit
    value: "Period 15.2 (+1.0/-0.7) yr (13.7 with the Pan-STARRS1 frame free), eccentricity 0.10 (95% 0.03-0.20), inclination 158 deg, separation about 8 au or 85 mas"
  - label: Held-out check
    value: "A fit using only one 2026 frame predicted the May 2025 and two other March 2026 positions to within 11 mas in RA and 23 mas in Dec (about 1 sigma). The one 2021 position measured by then was 28 mas (2 sigma) south of its prediction"
  - label: Control stars
    value: "27 stars with 4 or more 2026 frames: mean offsets scatter by 4 mas (RA) and 7 mas (Dec); one star is off by 115 mas"
  - label: If a white dwarf
    value: "At least about 1.2 solar masses, and about 1.25-1.37 if it is as old as the visible star; lighter ones would be too bright"
plot:
  mode: timeseries
  x_label: Year
  y_label: North offset from the Gaia straight line (mas)
  y_ref: 0
  series:
    - label: Orbit fitted to all data
      color: "#257de0"
      style: line
      points:
        - [2009.8, 114.2]
        - [2010.31, 95.8]
        - [2010.81, 78.2]
        - [2011.32, 61.9]
        - [2011.83, 47.0]
        - [2012.34, 34.2]
        - [2012.84, 23.2]
        - [2013.35, 14.4]
        - [2013.86, 7.8]
        - [2014.36, 3.5]
        - [2014.87, 1.3]
        - [2015.38, 0.9]
        - [2015.89, 1.8]
        - [2016.39, 3.5]
        - [2016.9, 5.3]
        - [2017.41, 6.7]
        - [2017.91, 6.8]
        - [2018.42, 5.3]
        - [2018.93, 1.7]
        - [2019.44, -4.1]
        - [2019.94, -12.3]
        - [2020.45, -22.7]
        - [2020.96, -35.2]
        - [2021.46, -49.7]
        - [2021.97, -65.7]
        - [2022.48, -83.1]
        - [2022.98, -101.6]
        - [2023.49, -120.8]
        - [2024.0, -140.3]
        - [2024.51, -159.8]
        - [2025.01, -178.8]
        - [2025.52, -197.2]
        - [2026.03, -214.8]
        - [2026.53, -230.9]
        - [2027.04, -245.6]
        - [2027.55, -258.7]
        - [2028.06, -269.9]
        - [2028.56, -278.9]
        - [2029.07, -285.2]
        - [2029.58, -289.4]
    - label: Pan-STARRS1
      color: "#52514e"
      style: points
      points:
        - [2010.14, 110.7, 20.7]
        - [2011.194, 54.1, 10.5]
        - [2012.173, 38.9, 13.4]
        - [2013.19, 3.3, 15.2]
        - [2014.228, -11.8, 17.4]
        - [2014.936, -15.9, 16.1]
    - label: VST ATLAS
      color: "#f2a600"
      style: points
      points:
        - [2013.138, 73.0, 14.7]
        - [2013.193, 24.0, 14.1]
        - [2013.215, 24.7, 11.7]
        - [2013.256, 24.1, 15.8]
    - label: KiDS
      color: "#00b894"
      style: points
      points:
        - [2017.102, 7.9, 11.2]
        - [2018.206, 6.4, 8.9]
        - [2018.208, -9.5, 12.5]
        - [2019.306, -16.9, 9.1]
    - label: DECam
      color: "#f47230"
      style: points
      points:
        - [2021.171, -37.8, 15.7]
        - [2021.171, -68.7, 15.9]
        - [2025.381, -184.8, 12.1]
        - [2026.2, -222.5, 11.3]
        - [2026.2, -208.4, 13.1]
        - [2026.214, -193.7, 22.5]
        - [2026.222, -210.1, 16.2]
        - [2026.296, -233.5, 15.5]
        - [2026.299, -256.9, 13.8]
        - [2026.34, -232.8, 14.2]
        - [2026.364, -215.6, 19.9]
        - [2026.381, -216.0, 14.2]
images:
  figure: findings/followups/wdj1203-0351-dark-compact-companion-candidate/assets/companion-1p3-msun-upper-limit/orbit-and-mass.png
  figure_caption: "Left and middle: position minus Gaia's straight line, with parallax removed. Grey is what Gaia alone allows. Right: how much worse each companion mass fits; the shaded strip is a 1.2-1.38 solar-mass white dwarf."
reproduce:
  command: python3 findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/j2.py all 8 PS1,VST2013,VIKING,KIDS,c4d
  files:
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/orbit.py
      label: Orbit model, Gaia transit reader, likelihood and sampler
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/gonly.py
      label: Gaia-only posterior
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/measure.py
      label: Star positions on each image
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/model.py
      label: Image-distortion models compared on control stars
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/tie.py
      label: Tie to Gaia stars
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/ps1.py
      label: Pan-STARRS1 yearly positions
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/ground.py
      label: Collects the ground epochs
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/j2.py
      label: Joint posterior and mass and period profiles
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/prof.py
      label: Profile fits
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/sim.py
      label: Simulated 3 solar-mass companions
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/light.py
      label: White dwarf light folded into the mass limit
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/extra.py
      label: Residuals, control stars, forecasts
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/fig.py
      label: Figure
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/fetch.py
      label: Archive queries
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/eso.py
      label: VST, VIKING and KiDS cutouts
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/decam2.py
      label: DECam chip downloads
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/ground_final.csv
      label: The 28 ground positions
    - path: findings/followups/wdj1203-0351-dark-compact-companion-candidate/code/companion-1p3-msun-upper-limit/ground_controls.csv
      label: Control-star positions
  data_inputs: "The parent finding's bundled Gaia DR4 epoch astrometry (saved as gaia_epochs.csv); Gaia DR4 field stars; Pan-STARRS1 DR2 detections (MAST); VST ATLAS, VIKING and KiDS cutouts (ESO archive); DECam calibrated chips (NOIRLab Astro Data Archive); Montreal white dwarf cooling tables"
---

## Result

The parent finding had no upper limit on the companion's mass. The missing piece was a position well after Gaia DR4 ends in January 2020. Public DECam images from May 2025 and March to May 2026 supply it.

- One orbit fits everything (chi-squared 118.8 for 96 degrees of freedom, with the Gaia errors already scaled by 1.47 to match Gaia's own fit). A straight line gives 3,925.
- The companion is about **1.35 solar masses** if dark, on a 15-year, nearly circular orbit.
- A mass of 3 or more is disfavoured at about 3.6 sigma. The mass-gap and black-hole readings are therefore unlikely.
- A heavy white dwarf and a neutron star both still fit.

![Offsets from a straight line, and the fit quality at each companion mass](findings/followups/wdj1203-0351-dark-compact-companion-candidate/assets/companion-1p3-msun-upper-limit/orbit-and-mass.png)

## How the positions were measured

- Each star was fitted with the image's own star shape. The image was then tied to nearby Gaia DR4 stars with a local distortion model and a colour term.
- Control stars of similar brightness went through the same steps, each left out of its own tie. Their scatter (4 to 21 mas per frame) is the error used, plus 8 mas added in quadrature. The 8 mas was chosen after seeing that KiDS missed the Gaia orbit by about that much.
- The distortion models were compared by control-star scatter. The target's positions were on screen during that comparison.
- KiDS and VIKING overlap Gaia in time, so they check the method. With that extra 8 mas they agree with the orbit (chi-squared 5.0 for 12 values).
- Gaia alone, refitted with separate code, allows 2026 positions spread over hundreds of mas. The measured 2026 point is about 220 mas south of Gaia's straight line.

## How firm is it?

| Test | Mass (solar), 95% | 3 solar masses worse by |
|---|---|---|
| All data | 1.13-1.66 | 16.2 |
| Pan-STARRS1 frame offset free | 1.05-1.43 | 25.7 |
| No Pan-STARRS1 | 1.07-1.56 | 7.5 |
| No extra 8 mas error | 1.15-1.71 | 19.4 |
| 15 mas extra error | 1.10-1.72 | 11.3 |

- An early fit without any DECam data gave 1.25 (95% 1.03-1.72), so the new images and the older ones agree.
- The Pan-STARRS1 question in the parent finding remains. A free offset of (-17, -22) +/- 6 mas improves chi-squared by 9.6, although control stars show almost no offset. The offset lowers the mass by about 0.1.
- The fits assume a visible star of 0.84 +/- 0.05 solar masses, from the parent's photometry. Priors are flat in log mass and log period. Run the scripts from inside the code folder.

## What is the companion?

- **White dwarf.** Its light would pull the measured motion inwards, so a bright one needs a larger mass. With Montreal cooling tracks and an age of at least the visible star's 4.8 billion years, 1.1 solar masses or less is excluded or strongly disfavoured. At exactly that age only about 1.3 or more fits well. The tracks stop at 1.33 solar masses, so heavier values are extrapolated.
- **Two ordinary white dwarfs in a tight pair.** Pairs of 0.60 to 0.70 solar masses would be too bright. A pair of about 0.75 with helium atmospheres and ages near 12 billion years is only mildly disfavoured.
- **Neutron star.** The mass fits well. The nearly circular orbit would need a very small birth kick, or later rounding by the visible star's giant phase.

The astrometry alone favours a neutron star over a white dwarf by about 3 to 1 (1.3 to 1 with the Pan-STARRS1 frame free). This compares a flat 0.9-1.37 white dwarf mass range, aged 4.8 to 9 billion years, with the usual neutron star masses. Neutron stars that stay bound in wide, circular orbits should be much rarer. With an assumed prior of 20 to 1 for a white dwarf, the odds are roughly **88% white dwarf, 11% neutron star, 1% anything else**. These odds are a judgment and rest mostly on that prior.

## What would settle it

- **Direct imaging in the January to June 2027 season.** The companion should be 80 to 93 mas from the visible star, near position angle 24 degrees (12 to 41) in March 2027. Sharp space imaging near 0.9 microns could look for a white dwarf 4 to 6 magnitudes fainter. A deep non-detection would favour a neutron star.
- **Gaia DR5**, with data to 2025, should sharpen the mass. A value clearly above 1.38 would rule out a white dwarf.
- **More DECam frames.** Yearly positions good to 5 mas tighten the period and mass.

## Limits

- The 2013 VST positions fit least well (chi-squared 18.9 for 8). The z-band one is 55 mas off in declination.
- A DECam frame from 25 March 2021 was dropped: the target and several other Gaia stars are missing from it.
- One of the 27 control stars is 115 mas off in 2026. The cause was not found. The target's nine 2026 frames cover four filters and several pointings, and agree with each other within the errors.
- Several other DECam frames could not be downloaded because the archive timed out. ZTF was not used, since it is about ten times less precise per epoch.
- No spectrum exists, so the visible star's type and mass rest on photometry.

Claude (Anthropic) did the analysis and drafting for James Guillochon.
