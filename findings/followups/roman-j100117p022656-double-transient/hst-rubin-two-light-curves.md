---
parent: roman-j100117p022656-double-transient
id: hst-rubin-two-light-curves
title: "HST and Rubin split the pair: A is fading while B is still rising, most likely two Type Ia supernovae in one galaxy"
kind: follow-up
author: James Guillochon (@guillochon)
date: "2026-12-23"
summary: >-
  New public HST imaging (Dec 23) and Rubin stamps (Dec 6-22) give separate light curves. B/A rose from 0.85 to 4.5.
  Both fit Type Ia supernovae near z=0.77 peaking about 13-18 days apart. Lensing is disfavored but not excluded.

reproduce:
  command: sh findings/followups/roman-j100117p022656-double-transient/code/hst-rubin-two-light-curves/run_all.sh
  files:
    - path: findings/followups/roman-j100117p022656-double-transient/code/hst-rubin-two-light-curves/run_all.sh
      label: Full command sequence
    - path: findings/followups/roman-j100117p022656-double-transient/code/hst-rubin-two-light-curves/rubin_split_AB.csv
      label: Separate Rubin r, i, z fluxes of A and B for each night
    - path: findings/followups/roman-j100117p022656-double-transient/code/hst-rubin-two-light-curves/roman_AB.csv
      label: Independent Roman photometry of A and B in all 24 exposures
    - path: findings/followups/roman-j100117p022656-double-transient/code/hst-rubin-two-light-curves/out_controls.txt
      label: Injected pairs and rotated pairs
    - path: findings/followups/roman-j100117p022656-double-transient/code/hst-rubin-two-light-curves/out_salt3.txt
      label: SALT3 fits against redshift, separate and as one supernova seen twice
  data_inputs: "HST program 17998 (jfq8on010, F606W), Roman program 1049, Rubin alerts from ANTARES, ALeRCE and Fink, all public"

images:
  figure: findings/followups/roman-j100117p022656-double-transient/assets/hst-rubin-two-light-curves/fig_two_supernovae.webp
  figure_caption: >-
    Top: the pair before the event, on Dec 8 (Roman) and on Dec 23 (HST), north up and east left. Bottom: separate
    light curves of A and B with Type Ia (SALT3) fits at z=0.771, and the flux ratio. HST F606W is bluer than r, so
    the HST points should not be compared directly with the r-band curves.

evidence:
  - label: New data
    value: HST ACS F606W, 2 x 400 s, 2026-12-23 11 UTC; 200 Rubin difference stamps, 2026-12-06 to 12-22
  - label: HST pair
    value: Separation 0.818"; A 176 +/- 35 nJy after removing host light, B 800 +/- 35 nJy
  - label: Flux ratio B/A
    value: 0.85 +/- 0.07 (Roman F062, Dec 8) to 4.5 +/- 0.9 (HST F606W, Dec 23); Rubin i 0.67 to 2.3
  - label: Type Ia fit at z=0.771
    value: A peaks near Dec 9 at M_B = -19.35; B peaks near Dec 27 at M_B = -19.70
  - label: Time between peaks
    value: 18 d (separate shapes) or 13 d (one shared shape); 12-21 d for z = 0.72-1.0
  - label: Lensing test
    value: The later source is about 1.35 times brighter at peak; a simple two-image lens makes the later image fainter
---

## Findings

Claude did the analysis and drafting for this follow-up.

**The two sources do not vary together.**
- HST observed the field on 2026-12-23 for an unrelated survey (program 17998). Both sources are there, 0.818" apart, and both appear in each of the two exposures.
- B is now about 4.5 times brighter than A. On Dec 8 it was 0.85 times as bright. The filters differ slightly (F606W is bluer than F062), but Rubin shows the same change within single filters.
- I split the pair in 200 Rubin difference stamps, using the Roman positions and the PSF supplied with each stamp. In r, A fell from 862 +/- 73 to 358 +/- 85 nJy between Dec 8 and Dec 19, while B rose from 524 +/- 72 to 1190 +/- 85 nJy. In i, A fell from 1610 +/- 89 to 1028 +/- 168 nJy by Dec 22, and B rose from 1083 +/- 89 to 2342 +/- 167 nJy.
- So the "achromatic flux ratio" in the finding was a snapshot, taken as the two light curves crossed.

**Controls.**
- Pairs injected into the same Rubin stamps came back without significant bias. In the deepest i-band nights the scatter was up to about twice the formal error, so I added an error floor (50 nJy in r, 75 nJy in i and z). The errors above include it.
- Turning the assumed pair by 90 degrees makes the fit worse in all ten night-and-band groups with six or more stamps, by 51 to 1059 in chi-squared.
- My own Roman photometry gives gains on Dec 8 of about 710 (A) and 650 (B) nJy in F062, matching the finding (721 and 611).
- The Rubin templates were taken in 2025, well before the event.

**Both look like Type Ia supernovae.**
- At the galaxy's redshift (0.771) the SALT3 fits give normal brightness and color for both without magnification: M_B = -19.35 and -19.70, color 0.01 and 0.05.
- The core-collapse and Type Ia templates in `out_cc.txt` were fitted with free dust. Type Ia models fit best for both sources. At z = 0.771 the best core-collapse model has chi-squared 80 for A and 50 for B, against 49 and 29 for the Hsiao Type Ia model.
- The light curves alone allow about z = 0.72 to 1.0. They slightly prefer 0.85 to 1.0 over 0.771, by 6 to 9 in -2 ln(likelihood). That may reflect uncertain near-infrared and ultraviolet templates; it is the weakest part of the case for this galaxy as the host.

**One supernova seen twice?**
- The light curves cannot rule this out. A single shared shape fits as well as two separate ones (69.9 against 68.3 at z = 0.771, with two fewer parameters).
- The order of the images argues against it. In a simple two-image lens (singular isothermal), the first image to arrive is the brighter one. Here the later source is 1.2 to 1.4 times brighter at peak. The data alone show it: B in i on Dec 22 is already 1.45 +/- 0.13 times A on Dec 8, when A was near peak.
- The brightness argues against it too. For the measured delay, such a lens would magnify the two images by a total of about 5 to 45 if it lies at z = 0.5 to 0.77. At z = 1.0 the fits leave room for a total of only about 2 to 3. A lens at z = 0.3 needs less magnification, but then the first image should be at least 4 times brighter than the second.
- The z = 0.771 spiral is not massive enough. For a velocity dispersion near 130 km/s (my assumption) its Einstein radius is under 0.13" for sources out to z = 1.15; 0.41" is needed.
- An unseen lens between A and B would need a velocity dispersion of about 130 to 440 km/s. The earlier JWST follow-up found nothing there.
- Microlensing or a complex lens could change the brightness order, so these arguments are strong but not proof.

**Conclusion.** The best explanation is two Type Ia supernovae in the z = 0.771 galaxy that peaked two to three weeks apart. My judgment, not a calculation: about 90% two supernovae, 5% lensing, 5% something else. A second Type Ia within 20 days in a given galaxy of this mass has a chance of roughly 1 to 6 in 10,000, assuming 0.1 to 0.5 such events per century per 10 billion solar masses. That is rare, but Rubin follows many supernovae.

**Limits.** No spectrum exists. No Roman epoch after Dec 8 was public on Dec 23. The stamp service lacked 78 of 278 alerts, including all from Dec 7. The error floor and template choices were made after seeing the data.

**What would settle it.** The fits predict B peaks around Dec 24-29. A spectrum of both sources, while B is near peak, would give the type, the redshift, and the difference in age. Other fields in the same HST program also have F435W images; I found none public for this one on Dec 23.
