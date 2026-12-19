---
parent: ngc-3621-hsc-44261340-fade
id: archive-sweep-2004-2013
title: "ESO images suggest HSC 44261340 had faded in the optical by April 2009; other archives add only outburst limits"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-19"
summary: "A sweep of ESO, GALEX, Swift, WISE, Spitzer and NOIRLab data from 2004–2013 finds the star at least 2.4× fainter in the optical by April 2009, with a weaker hint by February 2008. No UV or optical outburst is seen in any covered epoch."
evidence:
  - label: "Optical fade (ESO)"
    value: "FORS2 691 nm, 2009-04-25: −0.21 ± 0.17 μJy against 0.77 μJy expected at 2003 brightness, 5.6σ below. FORS2 R, V and 667 nm continuum images from 2009-12 to 2010-03 are 2.7–3.6σ below."
  - label: "Earlier hint"
    value: "WFI Rc, 2008-02-15: 0.15 ± 0.26 of the 2003 flux, 3.2σ below (2.0σ with frame-correlated errors)."
  - label: "Check on data where the star is present"
    value: "FORS1 I-band 1999-04-16 recovers 1.39 × the 2003 flux, matching the star's known brighter I-band state in 1999."
  - label: "Outburst limits"
    value: "GALEX, 9 visits 2005–2008: M > −7.4 to −8.2. Swift UVOT 2011–2012: M > −6.0 to −6.4 (stack). CTIO 0.9 m and 4 m, 2007–2012: M > −7.3 to −9.4. All 3σ, absolute AB."
images:
  figure: findings/followups/ngc-3621-hsc-44261340-fade/assets/archive-sweep-2004-2013/summary.webp
  figure_caption: "Top: ESO measurements at the star relative to its 2003 Hubble brightness (1 = unchanged, 0 = gone). The 1999–2001 points are pre-fade checks. Bottom: 3σ limits on a new source at the star (absolute AB magnitude) for every covered epoch in the window (shaded)."
  figures:
    - src: findings/followups/ngc-3621-hsc-44261340-fade/assets/archive-sweep-2004-2013/eso.webp
      caption: "ESO data at the star. Columns: data, 2003 Hubble scene model with the star at its 2003 brightness, and data minus the scene without the star. Rows: FORS1 I 1999 (pre-fade check), WFI Rc 2008, FORS2 691 nm 2009, FORS2 R 2009 (chip edge) and FORS2 V 2010. Each stamp is 6″."
    - src: findings/followups/ngc-3621-hsc-44261340-fade/assets/archive-sweep-2004-2013/uv.webp
      caption: "GALEX FUV/NUV atlas images (2005–2008) and Swift UVOT differences (2011–12 minus 2017–2024), with per-visit GALEX photometry and per-epoch Swift significances at the star."
    - src: findings/followups/ngc-3621-hsc-44261340-fade/assets/archive-sweep-2004-2013/noirlab.webp
      caption: "NOIRLab epochs inside the window: CTIO 0.9 m I (2007), 4 m Mosaic-2 R (2009) and NEWFIRM Kₛ (2011), each with its later reference and the PSF-matched difference. The star is circled."
    - src: findings/followups/ngc-3621-hsc-44261340-fade/assets/archive-sweep-2004-2013/wise-spitzer.webp
      caption: "WISE 2010 stacks, NEOWISE 2014–2023 references and their differences in W1 and W2, with per-visit forced photometry and the Spitzer MIPS 24 μm image of June 2004 (orange: the IRS slit position of 2006)."
reproduce:
  command: "python3 findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/summary_figure.py"
  data_inputs: "Raw and calibrated frames from the ESO, MAST (GALEX), HEASARC (Swift), IRSA (WISE, Spitzer, z0MGS) and NOIRLab archives, about 15 GB, downloaded by the scripts and not committed. The summary figure needs only the committed result files."
  files:
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/README.md
      label: "What each folder does, run order and method"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/eso/scene_fit.py
      label: "ESO scene-model photometry"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/eso/eso_results.json
      label: "ESO coverage and results for every in-window dataset"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/uv/results.json
      label: "GALEX, Swift UVOT and z0MGS results"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/noirlab/noirlab_results.json
      label: "NOIRLab coverage and results"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/wise_spitzer/results_wise_spitzer.json
      label: "WISE and Spitzer results"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/archive-sweep-2004-2013/summary_figure.py
      label: "Summary figure"
---

## What we checked

We searched the ESO, GALEX, Swift, WISE/NEOWISE, Spitzer and NOIRLab archives for every image of HSC 44261340 taken inside the 2004.4–2012.9 disappearance window. For each dataset we checked from headers or refitted coordinates whether the star's position actually falls on the detector. Where it does, we measured the star or a limit, with noise taken from random positions in the same crowded disk.

## ESO: the optical fade by 2009

We fitted each ground-based frame with a model of the field built from the 2003 Hubble image, smoothed to the ground-based seeing, plus a free point source at the star. The model contains the star at its 2003 brightness, so the free term measures the change since then. The method recovers the star in FORS1 I-band images from April 1999 at 1.39 × its 2003 flux. That matches the star's known brighter I-band state that year.

| Date | Data | Flux / 2003 | Below 2003 |
|---|---|---|---|
| 2008-02-15 | WFI Rc, 4 × 300 s | 0.15 ± 0.26 | 3.2σ (2.0σ conservative) |
| 2009-04-25 | FORS2 691/55, 2 × 2000 s | −0.27 ± 0.23 | 5.6σ |
| 2009-12-14 | FORS2 R pre-image, 3 × 50 s | 0.09 ± 0.34 | 2.7σ (near the chip edge) |
| 2010-03-11 | FORS2 v_HIGH, 260 s | 0.03 ± 0.31 | 3.2σ |
| 2010-03-12 | FORS2 667 nm continuum, 2 × 300 s | 0.19 ± 0.22 | 3.6σ (2.7σ conservative) |

The April 2009 frames are the same ones used in the [archival audit](https://skydex.org/ngc-3621-hsc-44261340-fade#followup-vlt-spitzer-jwst-bolometric-collapse), which found a milder 2.27σ deficit with colour-calibrated field-star photometry. The scene fit here models the crowded neighbourhood directly. Its significance depends on a bias correction for the crowding (−0.04 to −0.4 μJy, from nearby test positions); without it the fluxes would be more negative still.

With the [April 2011 near-infrared result](https://skydex.org/ngc-3621-hsc-44261340-fade#followup-faded-by-april-2011), this suggests the star had faded in the optical by April 2009, and possibly by early 2008. An optical fade can come before the infrared one if dust forms, so this dates the optical fade rather than the star's final disappearance.

Most other ESO data in the window miss the star. NACO and SINFONI (2009) were pointed at the nucleus 68″ away. There is no ISAAC epoch between January 2004 and November 2012. No FORS2 slit, GIRAFFE fibre, X-shooter slit or UVES pointing includes the star. Nebular-line filters (Hα, [OIII], He I, He II) can't be measured this way, and APEX LABOCA's 19″ beam is far too coarse.

## Outburst limits from the other archives

None of these can see the quiet star, but they limit any outburst during the window:

- **GALEX:** the 12,107 s atlas image is 9 visits from 2005-02 to 2008-01. Fluxes at the position stay constant across visits (FUV χ² = 2.1 and NUV χ² = 3.0 for 8 degrees of freedom; largest excess +1.7σ). Each visit rules out a new source brighter than M = −7.4 to −8.2.
- **Swift UVOT:** 11 epochs in August 2011 and August 2012, in UVW2, UVM2 and UVW1. No epoch stands out (largest +1.2σ). The 2011–12 stack rules out a source brighter than M = −6.0 to −6.4 compared with 2017–2024 images.
- **NOIRLab:** CTIO 0.9 m B/V/R/I on 2007-04-21, 2008-05-02 and 2012-06-15/16, and 4 m Mosaic-2 R on 2009-05-26. Nothing is detected, ruling out outbursts brighter than M = −7.3 to −9.4. These images are 1.4–3.8 mag too shallow for the star itself.
- **z0MGS:** its GALEX maps show no source at the star, but the coarser beam only rules out sources brighter than M ≈ −10.

## Data that can't constrain the star

- **WISE, June and December 2010:** 2010 minus NEOWISE 2014–2023 gives +7.1 ± 9.9 μJy (W1) and +4.0 ± 16.5 μJy (W2). The Spitzer fade predicts about 3 μJy in 2010, and even an unfaded star would give under 1σ at WISE's 6″ resolution in this disk.
- **Spitzer:** no image of the star between May 2009 and the end of 2013, so the warm mission never observed it. MIPS 24 μm (June 2004) gives −33 ± 389 μJy, 3σ < 1.2 mJy, about 50× above what the 300 K dust now seen by JWST would emit. The 2006 IRS spectrum mapped the nucleus; the star fell in the 5–7.6 μm slit for only about 29 s.
- **NOIRLab instruments that point elsewhere:** SMARTS ANDICAM (133 frames) and the CTIO 1 m Y4KCam point 26–78′ away. The 2010 CTIO 4 m spectrum targeted a star 72′ away.

## Gaps and limits

- No ultraviolet data cover January 2008 to August 2011, and all epochs are snapshots: a transient lasting days to weeks could fall between them.
- The optical frames were not flat-fielded; the ESO fits rely on the local scene model and the NOIRLab differences on PSF-matched subtraction.
- Photon-level GALEX light curves within visits weren't attempted. IRSA failed to serve 78 WISE frames, including the two latest NEOWISE visits.

## Data and analysis

The data come from the ESO Science Archive, MAST (GALEX), HEASARC (Swift), IRSA (WISE, NEOWISE, Spitzer and z0MGS) and the NOIRLab Astro Data Archive. Anthropic Claude ran the searches and measurements and drafted this note. James Guillochon takes responsibility for it.
