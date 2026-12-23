---
parent: ngc-7250-hsc-85058936-fading
id: timing-lbt-and-pulsation-test
title: "One large-amplitude pulsating star fits every Hubble epoch, so no disappearance is needed"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "New photometry of 22 Hubble images confirms the fade, but one long-period star with a swing of about 2.5 mag or more fits all of it. The F160W flux is less certain than reported. LBT, Spitzer and JWST do not settle the case."
evidence:
  - label: "Late 2013 light curve"
    value: "F350LP rose from 196 ± 11 to 242 ± 8 nJy in 22 days, then fell to 175 ± 11 nJy 52 days later. F814W was 587 ± 36, 713 ± 47 and 614 ± 39 nJy."
  - label: "Later epochs"
    value: "F814W 136 ± 41 nJy (aperture) or 129 ± 23 nJy (PSF) in October 2015. The four 2023 visits together give 20 ± 11 nJy (3σ limit 53 nJy), a fade of more than 2.8 mag."
  - label: "Pulsation test"
    value: "A single pulsator fits the 16 F350LP and F814W points with chi-squared 4.7 to 6.1 for three light-curve shapes. F814W swings of 2.5 mag or less fail; 3 mag passes. Fitted periods run from about 270 days to the 1,500-day search edge, so the period is not measured."
  - label: "F160W control test"
    value: "Positions placed the same way along the star's spikes scatter by 280 nJy after averaging three visits, because the errors repeat (correlation 0.88). My flux is 1,100 ± 350 nJy, against 1,841 ± 107 nJy published."
  - label: "Other telescopes"
    value: "LBT covered the position on 2014-10-22, but a bright-star bleed trail defeats the measurement. The best Spitzer pair shows no change: −5.4 ± 4.9 μJy at 3.6 μm and +7.2 ± 5.0 μJy at 4.5 μm."
images:
  figure: findings/followups/ngc-7250-hsc-85058936-fading/assets/timing-lbt-and-pulsation-test/figure.webp
  figure_caption: "Top: Hubble F814W images in 2013, 2015 and 2023. Bottom left: late 2013 fluxes with the pulsation fit. Bottom right: all F814W epochs with the same example fit. The 570-day period is one of many allowed."
reproduce:
  command: "python3 findings/followups/ngc-7250-hsc-85058936-fading/code/timing-lbt-and-pulsation-test/check.py"
  data_inputs: "Python 3 with numpy, and the attached light-curve table. The other scripts record the image measurements from public HST, LBT and Spitzer files."
  files:
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/timing-lbt-and-pulsation-test/check.py
      label: "Fade limit and pulsation fits"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/timing-lbt-and-pulsation-test/hst_lightcurve.csv
      label: "Fluxes and errors for 22 Hubble visits"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/timing-lbt-and-pulsation-test/archive_checks.csv
      label: "Archive data checked and their limits"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/timing-lbt-and-pulsation-test/README.md
      label: "Guide to the measurement scripts"
---

## Result

The fade is real. It does not require a star to have disappeared. One pulsating red star with a large swing in brightness fits every F350LP and F814W measurement. I therefore disagree with calling this a strong failed-supernova candidate. Collapse is still possible, but nothing measured so far favors it.

## Hubble light curve

I measured 22 combined images again, one per visit and filter, with an aperture method and a PSF fit. Each error comes from control positions with a similar local background. Stars in the same images set the relative scale of each 2013 and 2015 visit.

- F350LP makes a smooth dome over 75 days. It peaks near 20 October 2013. Faint comparison stars have a median scatter of 5 percent.
- F814W follows the same pattern, with only three points.
- F555W rose from 61 ± 15 to 119 ± 16 nJy between 28 September and 24 November. That is about 3σ here, not the 4.8σ reported before.
- The star was still present in October 2015. The 2023 stack gives 20 ± 11 nJy, which is not a detection.

## Pulsation test

I fitted one repeating curve to 16 points: 11 in F350LP, four in F814W, and the 2023 stack. I tried a sinusoid in magnitudes, one version with a broader minimum and one with a broader maximum. The fit limit was chi-squared below 21.2, for 10 degrees of freedom. I chose this test and the limit after seeing the light curve.

The swing in F814W must be about 2.5 mag or more. That is far too large for an ordinary red supergiant. It suits an extreme Mira-type star, or a star whose dust also varies. The dense 2013 data cover less than one cycle, and only two later epochs exist. Many periods work, and I searched only up to 1,500 days, so this shows that pulsation is possible. It does not prove it.

Luminous stars like this are known. The [SPIRITS survey](https://doi.org/10.3847/1538-4357/ab1a41) found 58 very luminous infrared variables in nearby galaxies, most with periods over 1,000 days. Its authors suggest massive AGB stars, red supergiants losing mass quickly, and interacting binaries.

## Luminosity is less certain

The F160W source lies 0.7″ from the center of a bright diffraction spike. I repeated the same fit at 83 matching positions along the star's four spikes. The three visits share one roll angle, so their errors repeat. Averaging them does not help much. After removing the control offset and calibrating on isolated stars, I get 1,100 ± 350 nJy. The earlier flux came from a different spike subtraction, which I did not rerun. Its error should be tested the same way.

At 19.8 Mpc, blackbody fits give log L/L☉ of about 4.7 for 1,000 nJy and 4.8 to 4.9 for the published flux. Temperatures run from about 2,800 to 3,600 K. These values fit a luminous AGB star or a modest red supergiant.

## Other explanations

- **Failed supernova:** [N6946-BH1](https://doi.org/10.1093/mnras/stx816) had an outburst near 10⁶ L☉ before it vanished. This source was at least ten times fainter in late 2013, and it was rising at first. An earlier outburst would have been missed.
- **Merger or dusty eruption:** a slow fade over two years is possible. The F555W rise is the wrong direction for a source that is steadily getting redder, but it is only a 3σ change.
- **Dusty survivor:** a star of the same luminosity hidden by 600 to 1,000 K dust would give about 5 to 7 μJy at 4.5 μm. Spitzer's error is 5 μJy, so it cannot rule this out.

My rough judgment, not a calculation: 75% a large-amplitude or dust-varying luminous red star, 15% a merger or dusty eruption, 5% a failed supernova, 5% something else.

## Archive checks

- **LBT, new here:** LBC took 30 public 240-second frames in B, V, R and I on 22 October 2014. The source sits at the edge of the bleed trail from a bright star 8.9″ away. I tried a masked PSF fit and a mirror subtraction. Neither gave steady fluxes for the constant neighbor 1.2″ away, so I quote no limit.
- **Spitzer:** this check adds 3.6 μm. Only pairs with nearly the same roll angle are useful. I quote the pair with the smallest control scatter, 5 September 2014 minus 14 September 2015.
- **JWST:** I confirm that the position falls in the detector gap in both 2022 filters.
- **Before 2013:** I found only short exposures from the Kitt Peak 0.9 m in December 2010. I did not download them.
- **Subaru:** the SMOKA archive did not respond on 23 December 2026. The July 2014 images remain unmeasured.

## What would settle it

A new deep Hubble or JWST image can test this. A return to the 2013 brightness would prove the star survived. A few near-infrared visits over two years would measure a period. If JWST finds nothing out to 5 μm, collapse becomes much more likely.

## AI disclosure

Claude (Anthropic) did the analysis and drafted this text under James Guillochon's direction. No outside astronomer has checked it.
