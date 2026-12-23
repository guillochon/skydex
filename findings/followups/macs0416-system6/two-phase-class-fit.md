---
parent: macs0416-system6
id: two-phase-class-fit
title: "One light curve seen at two phases fits both images, most like a core-collapse supernova; no third image seen in 2019"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "Joint fits favor a normal core-collapse supernova over Type Ia, superluminous and tidal disruption models. The fluxes need B to lag A but do not measure the delay. Unused 2019 Hubble images show no significant flash at the third image."
reproduce:
  command: "Follow findings/followups/macs0416-system6/code/two-phase-class-fit/README.md in a scratch copy of that folder"
  files:
    - path: findings/followups/macs0416-system6/code/two-phase-class-fit/README.md
      label: Order of scripts and meaning of tables
    - path: findings/followups/macs0416-system6/code/two-phase-class-fit/gfit.py
      label: Joint two-image fit
    - path: findings/followups/macs0416-system6/code/two-phase-class-fit/class_evidence.csv
      label: Evidence by class under ten sets of assumptions
    - path: findings/followups/macs0416-system6/code/two-phase-class-fit/recovery.csv
      label: Recovery test on 32 simulated events
    - path: findings/followups/macs0416-system6/code/two-phase-class-fit/hst_phot.csv
      label: Hubble forced photometry at A, B and C
    - path: findings/followups/macs0416-system6/code/two-phase-class-fit/forecast.csv
      label: Predicted fluxes at C in 2019 and at A and B in 2026-2027
  data_inputs: "Public STScI images: JWST 6882, 5890, 1208, 1176, 2883, 3538; HST 17908, 13496, 12459, 13459, 13386, 15117 (BUFFALO), 16729. sncosmo templates. MAST and ESO archive listings, 2026-12-23."
images:
  figure: findings/followups/macs0416-system6/assets/two-phase-class-fit/figure.webp
  figure_caption: "Top: difference images, each on its own scale, north up and east left. Dark lobes are subtraction residuals from bright galaxies. Bottom: the measured fluxes with one well-fitting Type II, Ia and tidal disruption model, and the flux of A each class predicts for the Webb visit of 7 December 2026. The predictions extrapolate most templates."
evidence:
  - label: Best class
    value: "Type II or Ib/c (they differ by only 0.8 in ln evidence). Ia is lower by 4.4, tidal disruption by 4.0, superluminous by 8.3"
  - label: Recovery test
    value: "Ia vs core collapse separates well. 4 of 8 simulated tidal disruptions came out as Type II, by up to 2.4 in ln evidence"
  - label: Delay from fluxes alone
    value: "B after A. Equal phase is worse by 12 in ln evidence. Any lag from about 20 to at least 180 days is allowed"
  - label: Third image C
    value: "15 ± 8 nJy (six HST images, Aug-Sep 2019). Only one of five lens models puts the event in that window"
---

## Result

One source seen at two phases explains both images. A normal **core-collapse supernova** fits best and needs no unusual brightness or dust. This is a photometric classification, not a confirmed one. A tidal disruption is not excluded.

The data do not measure the delay, so they say nothing about the expansion rate.

Claude did the analysis and drafting for James Guillochon.

## The key fluxes hold up

I re-measured the changes with separate registration, control positions and code.

| Date, filter | A (nJy) | B (nJy) |
| --- | ---: | ---: |
| 2025-09-02 F140W | 163 ± 17 | 8 ± 18 |
| 2026-01-10 F150W | 67 ± 7 | 84 ± 6 |
| 2026-01-10 F210M | 150 ± 11 | 141 ± 11 |
| 2026-01-10 F300M | 192 ± 16 | 119 ± 15 |
| 2026-01-10 F444W | 131 ± 8 | 77 ± 10 |

Errors are the scatter at control positions of similar brightness. The pre-event F150W and F444W pairs give no change at A or B. F300M is the weakest band. With the other January 2024 reference, A drops to 148 ± 27, and the two references differ by 46 ± 25 at A.

## The joint fit

I fit all ten published fluxes at once. The source sits at z = 1.895. The delay is free from 50 to 105 days, wider than the predicted 66-92. Each magnification is free around the lens-model value, with extra scatter for microlensing (0.25 in ln μ at A, 0.45 at B). Dust is free, with less dust preferred. Each class has its usual spread of peak brightness. Errors include the scatter between control positions, a 7% (Webb) or 12% (Hubble) calibration term, and a 12-18% allowance for imperfect templates.

The library has 58 supernova templates, 18 cooling blackbodies for superluminous supernovae and 45 blackbody flares for tidal disruptions.

| Class | ln evidence vs Type II | Range over ten setups | Typical fit |
| --- | ---: | ---: | --- |
| Type II (IIP, IIL) | 0 | 0 | M_B about −17.1, A_V about 0.2, A at 43-62 days after peak |
| Type Ib/c | −0.8 | −1.8 to −0.5 | A_V about 0.2, needs A/B flux ratio about 3 |
| Type IIn | −2.4 | −3.6 to −0.8 | A_V about 1.6 |
| Tidal disruption | −4.0 | −4.3 to −1.5 | A_V about 2 |
| Type Ia | −4.4 | −5.5 to −1.7 | A_V about 1.6, too bright at 3 µm for A |
| Superluminous | −8.3 | −9.7 to −0.1 | Must be far fainter than its class |

The setups change the photometry, errors, dust prior, luminosity prior, delay range, microlensing and which bands are used. Dropping Hubble weakens the case against Ia most. A flat dust prior weakens the case against a tidal disruption most. With flat luminosity priors, superluminous shapes fit as well as Type II, so their rejection rests on brightness alone. A rare "super-Chandrasekhar" Ia template lies 2.7 below Type II, and scores higher than Type II in two setups. Such events are very rare.

Volume rates also favor core collapse. I assumed core-collapse supernovae are roughly a thousand times more common than tidal disruptions at this redshift. The table does not include that factor.

**A microlensed star does not fit.** Lensing does not change the color of a single unresolved star. One shared color for A and B gives χ² = 22.7 for 3 degrees of freedom (p = 5 × 10⁻⁵). With errors 1.5 times larger, p = 0.02. Two unrelated stars, or a star that changed color, are not covered by this test. The earlier audit gives brightness and duration arguments against a star.

## How far to trust the class

I simulated 32 events, eight per class, matched to this event and with its real errors. Each was fit without its own template.

- Type Ia: 7 of 8 recovered. The other came out as Type IIn.
- Type II: 6 of 8 recovered.
- Type Ib/c: 5 of 8 recovered. Confusion with Type II is common.
- Tidal disruption: 4 of 8 recovered. The other 4 came out as Type II, by at most 2.4.

The real event prefers Type II over tidal disruption by 4.0, or 3.0 with my photometry. That is beyond all eight simulated disruptions, but below seven of the eight simulated Type IIs, which gave 7-10. Eight is a small sample.

## The fluxes demand a lag, but do not measure it

I repeated the fit with the delay free from −120 to +180 days. Equal phase is worse than the best delay by 12 in ln evidence, and B leading A is worse by about 11. Lags below about 20 days are disfavored by 3 or more. Above that the curve is nearly flat: the predicted 66-92 days costs 1.4-2 relative to 130-150 days. This supports the claimed order of the images, but not a delay value.

## A third image, five to six years earlier

The lens models place a third host image, C, at 64.04765, −24.06890. They predict C to lead A by 1,890-2,260 days. Light matching A's Hubble flash would have reached C between July 2019 and June 2020.

Neither earlier entry used the BUFFALO images from 2019-08-04 and 2019-09-06. They cover C in F105W, F125W and F160W.

| Date | F105W | F125W | F160W | Mean (nJy) |
| --- | ---: | ---: | ---: | ---: |
| 2019-08-04 | 9 ± 18 | 37 ± 18 | 14 ± 27 | 22 ± 12 |
| 2019-09-06 | 9 ± 17 | 3 ± 16 | 22 ± 22 | 10 ± 10 |

The mean of all six is 15 ± 8 nJy, not a detection. Fake 60 nJy sources added at C were recovered at 50 nJy in this aperture, so true limits are about 20% higher.

Only the Bergamini 2019 model puts the event firmly inside these dates. It predicts about 32 nJy in August and 23 nJy in September for a Type II, which these images cannot test. It predicts 45-70 nJy in August for the other supernova classes, which is mildly disfavored. Caminha 2017 is borderline. The other three models put the flash after September 2019. I found no other near-infrared visit until 2022. The next Hubble images, in August and October 2020, are ultraviolet or very broad optical, where a cooled supernova is faint. I did not measure those.

Webb shows no change at C in January 2026, as expected.

## No other public data after the event

The Hubble and Webb archive on 23 December 2026 lists no other public image of A or B after January 2025. STIS parallel frames from September 2025 and July 2026 miss all three images. The ESO archive lists no science exposure within about 5 arcminutes since July 2025; the same query returns older data.

## Is it still visible, and what would settle it?

Predicted change in nJy, median and 68% range:

| Date, filter, image | Type II | Type Ia | Tidal disruption |
| --- | ---: | ---: | ---: |
| 2026-07-06 F140W, A | 8 (6-12) | 10 (8-13) | 39 (26-51) |
| 2026-07-06 F140W, B | 16 (11-25) | 8 (7-10) | 28 (16-39) |
| 2026-12-07 F150W, A | 6 (5-8) | 6 (3-7) | 30 (19-39) |
| 2026-12-07 F277W, A | 30 (21-35) | 11 (2-13) | 57 (34-79) |
| 2026-12-07 F356W, A | 32 (20-49) | 14 (0-17) | 53 (30-77) |
| 2027-07-15 F277W, A | 13 (10-15) | 4 (0-4) | 36 (20-48) |

These late values extrapolate most templates and could be wrong by a factor of two or more. The ranges do not include that.

- **Webb, 7 December 2026 (program 9969).** This is the decisive data. F277W with little F150W means a Type II. Flux in both means a tidal disruption or other long-lived source. Almost nothing means Ia or Ib/c. MAST lists public release on 2027-12-07. The observing team can check now.
- **Hubble, 6 July and 11-14 August 2026 (program 17908).** Public between 2027-01-06 and 2027-02-15. One visit reaches about 17 nJy here. A supernova should be nearly gone. A clear detection of A in the combined visits would point to a disruption or active nucleus.
- **New Webb imaging.** A Type II should still be visible beyond 2.5 µm now, and marginal by mid 2027. F150W plus F277W is the useful pair.
- **The delay.** A Type IIP drops from its plateau about 100-120 days after explosion. That drop likely passed A around mid 2026 and B two to three months later. One December epoch cannot time it well. The four lens models already differ by about 16% either way, which limits any expansion-rate result.

## Caveats

- Most supernova templates are weakly tested beyond 1 µm rest wavelength. The result survives dropping F300M and F444W, or doubling the long-wavelength template error.
- The tidal disruption models are simple blackbodies with dust, without dust emission. The parent page tests more complex versions.
- I chose the class list, priors and rates by hand. I added the third-image and recovery tests after seeing the first photometry.
- My odds, as a judgment: core collapse 85%, tidal disruption or other accretion 6%, Type Ia 5%, anything else 4%.
