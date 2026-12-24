---
parent: psr-j1213-4415-spider-counterpart
id: tess-swift-heated-companion
title: TESS confirms the 5.8-hour heated star and Swift shows faint X-rays from it
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: Six TESS sectors confirm the 5.8154-hour period and refine it. Swift has 4 X-ray photons at the star against 0.16 expected. The hot side is near 8,500 K, cooler than claimed. A pulsar companion is very likely; the link to PSR J1213-4415 is still unproven.
reproduce:
  command: python3 findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/check.py
  files:
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/check.py
      label: Rebuilds the period, X-ray excess, look-alike limit and name-match odds from the tables here
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/tess_fold.py
      label: TESS light curves and period search
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/ephemeris.py
      label: Joint Gaia and TESS ephemeris
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/ephemeris_base.py
      label: Phases per sector and the double-period test
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/decam_differential.py
      label: DECam small-aperture photometry against field stars
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/swift_uvot.py
      label: Swift ultraviolet photometry
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/swift_xrt.py
      label: X-ray photon counts and random-position control
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/swift_xrt_fit.py
      label: Which star the X-ray photons follow
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/heated_model.py
      label: Heated Roche-shape star model and fit
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/model_summary.py
      label: Summary of the model fit
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/fermi_fold.py
      label: Fermi folding, shifted-period controls and injections
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/lookalikes.py
      label: Period search of the look-alike stars
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/phases.csv
      label: Phase of maximum for Gaia and each TESS sector
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/tess_folded.csv
      label: Folded TESS light, 12 bins per sector
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/decam_photometry.csv
      label: Remeasured DECam magnitudes
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/swift_uvot.csv
      label: Swift ultraviolet rates (counts per second)
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/swift_xrt_photons.csv
      label: X-ray photons within 200 arcsec
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/lookalikes.csv
      label: The 22 Gaia stars with similar scatter
    - path: findings/followups/psr-j1213-4415-spider-counterpart/code/tess-swift-heated-companion/fermi_phase.csv
      label: Weighted Fermi photons by phase
  data_inputs: "Gaia DR4 epoch photometry; TESS full-frame cutouts (TESSCut, sectors 10, 37, 64, 99, 100, 101); NSC DR2 and DELVE DR2 (NOIRLab Data Lab); Swift XRT and UVOT (observations 00047200001, 3, 4); Fermi-LAT photons 2008-2026; RACS and VAST catalogues (CASDA); ATLAS9 model atmospheres; NE2025 electron-density model"
images:
  figure: findings/followups/psr-j1213-4415-spider-counterpart/assets/tess-swift-heated-companion/figure.webp
  figure_caption: "Top left: Gaia and DECam brightness on the orbit, with the heated-star model. Top right: TESS light folded on the same orbit, one line per sector. Bottom left: phase of maximum light, showing the small period change. Bottom right: Swift X-ray photons around the star."
evidence:
  - label: TESS
    value: Same signal in 6 of 6 sectors, 2019-2026, each peaking within 0.02 cycles of the prediction
  - label: Period
    value: 0.24230954 +- 0.00000009 d (random error)
  - label: Brightest light
    value: BMJD_TDB 58509.8948 +- 0.0005
  - label: 11.63-hour orbit
    value: No sign of alternating cycles in TESS or Gaia
  - label: X-rays
    value: 4 Swift photons within 10 arcsec, 0.16 expected (chance 2e-5)
  - label: Temperatures
    value: Hot side averages 7,400 K and peaks near 8,450 K; night side near 5,900 K (model)
  - label: Size and distance
    value: Radius 0.09 Rsun per kpc of distance; 0.28 Rsun at the 3.1 kpc given by the pulsar's dispersion
  - label: Chance match
    value: 0 similar stars among 21 look-alikes in 40 sq deg; under 5e-4 expected in the gamma-ray region
  - label: Gamma-ray modulation
    value: None seen; under about 27% (95%)
  - label: Radio
    value: No RACS or VAST source; under about 0.8 mJy
---

## Findings

**The period is right.** I looked for the signal in TESS, which the finding did not use. TESS watches for weeks at a time, so it does not share Gaia's sampling gaps.

- All six sectors show the signal. The strongest peak is always within 0.002 h of 5.8154 h, and the brightest changing pixel is always at the star's position.
- Adding TESS gives P = 0.24230954 +- 0.00000009 d. This is 0.04 s shorter than the finding's value. The finding's period fits the combined phases worse (chi-square 26, against 5 for the new one).
- Heated stars often show small real shifts in the time of maximum. An unknown shift of 0.01 cycle would add about 0.0000002 d to the error.
- An 11.63-hour orbit with two unequal humps would leave a signal at half the frequency. TESS shows none, and neither does Gaia. The strong colour change also rules out a contact binary with two equal humps.
- Of 17 comparison stars with Gaia epoch data, none has power above 0.24 at this period. The target has 0.99.

**For pulsar observers.** For a circular orbit:

- Brightest light, with the pulsar nearest to us: BMJD_TDB 58509.8948 + N x 0.24230954.
- Pulsar's ascending node: BMJD_TDB 58509.9554 + N x 0.24230954.
- Radio eclipses, if any, should centre on *faintest* light, 0.5 cycle after the brightest. The finding's note that superior conjunction is near maximum light is true for the companion, not for the pulsar.
- The random timing error is about 2 minutes in 2027. Allow 4 minutes for shifts of the light curve.

**There are X-rays at the star.** Swift observed the field for 3.6 ks in 2012. The finding relied on catalogues and reported no detection. I counted photons directly.

- Four photons (0.9-1.9 keV) fall within 10 arcsec, where 0.16 are expected. None of 2,385 random positions in the field has as many.
- A second group of photons lies about 24 arcsec east. It matches a Gaia quasar candidate (G = 20.0) or a red star (G = 18.8). When both groups are fitted together, the target still has a test statistic of 11-13, or about 3.4 sigma, with 4-5 photons.
- A red dwarf 9 arcsec to the south fits the photons much worse. A red star 3.6 arcsec away cannot be separated from the target.
- The flux is about 6e-14 erg/s/cm2 (0.3-10 keV), good to a factor of two. That is about 1% of the gamma-ray flux, as for many pulsars with stripped companions.

This is a faint detection from few photons. It needs a deeper Chandra or XMM-Newton look.

**The hot side is cooler than claimed.** The finding gives 10,000-11,500 K, from a dereddened g - r of -0.166. That colour uses automatic-aperture magnitudes from its poorest-seeing images (1.9 and 1.6 arcsec). I remeasured all 16 g, r and i points in a small aperture against 42-70 field stars. The same pair of images gives -0.08 +- 0.03. Swift adds U = 20.3 and UVW1 = 21.5 (AB) near maximum. UVW1 - g is 2.3 +- 0.4. Models give 2.0-2.2 for 7,500-8,500 K and 1.4 for 11,000 K. U - g does not separate them.

I then fitted a star of Roche shape, heated on one side by an unseen source, to Gaia, DECam and Swift data.

- Night side: 5,900 +- 120 K. Without the DECam points it is 5,700 (5,100-5,900) K.
- Hot side: 7,400 K on average, 8,450 K at the hottest point (8,100-9,050).
- The star's nose reaches 0.75-0.97 of the way to the balance point with the pulsar, so it is large but need not be spilling over.
- The tilt is poorly known: 42-89 degrees.
- Two independent runs agree. The model is 0.07 mag too faint in g, so its colours are not perfect.

The finding's r-band amplitude (0.79 mag) comes from points that cover only phases 0.07-0.31. The model gives 0.93 +- 0.02 mag over the full orbit.

**What heats it?** The heating power is about 4.5e34 erg/s if sent equally in all directions. This is 3-8 times the gamma-ray power for 3-5 kpc, and normal for a fast pulsar's wind. A hot white dwarf or subdwarf with that power would outshine Swift's far-ultraviolet limit (UVW2 fainter than 22.0 at phase 0.58) by nearly 2 magnitudes or more, for any temperature up to 100,000 K and distances up to 4 kpc. The night side is also red. So the heater is dark in visible and ultraviolet light, as a pulsar would be.

**Redback or black widow?** Not settled. The light curve fixes the star's size only relative to its distance.

| Distance | Star's radius | Star's mass (5-95%) |
| :--- | :--- | :--- |
| 1.5-2.5 kpc | 0.20 Rsun | 0.016-0.031 Msun |
| 2.5-3.7 kpc | 0.28 Rsun | 0.034-0.103 Msun |
| 3.7-5.0 kpc | 0.39 Rsun | 0.10-0.24 Msun |

The pulsar's dispersion (60.5) gives 3.1 kpc in the NE2025 model. That puts the star between the two classes, near 0.06 Msun. But its temperatures are almost those of the redback PSR J2215+5135 (5,660 K and 8,080 K, 0.33 Msun; Linares et al. 2018), and black-widow night sides are usually far cooler. My judgment is about 65% redback at 4-6 kpc and 35% black widow or in-between. At 5 kpc the same model predicts a dispersion of 80, so a redback needs the model to be off by about a quarter.

**How strong is the link to PSR J1213-4415?** There are two separate questions.

1. *Is the star the gamma-ray source?* Very likely. I searched 20 Gaia fields (40 square degrees) for stars of similar brightness, colour and scatter. There are 21 others and none is smoothly periodic. That limits chance matches to under 0.0005 in the 95% gamma-ray region. The search cuts were set after seeing the target, so treat this as a guide. The X-rays add support.
2. *Is it that pulsar?* Probable, but less tested. The name gives only a coarse position. About 11% of random points in the gamma-ray region would also be called J1213-4415, so the name match is worth a factor of about 9, not an exact match. The stronger argument is that a gamma-ray source rarely hosts two such binaries. No orbit or exact position is public.

**Other checks**

- *Gamma rays:* I folded 18 years of Fermi photons (about 1,000 from the source) on the orbit. The modulation is 14 +- 8%, no more than at 19% of 596 shifted periods. Even a true 30% signal would be missed about 4 times in 10, so this tests little.
- *Radio:* No source within 22 arcsec in RACS at 0.9, 1.4 and 1.7 GHz, or in ten VAST epochs. The 5-sigma limits are about 0.7-1.0 mJy. This is not surprising for a faint pulsar.

## Limits

- The X-ray result was not planned in advance. I checked it with random positions, but there are only a few photons.
- The model assumes a 1.6 solar-mass pulsar, simple direct heating, and the finding's reddening. It ignores star spots and winds, which often shift light-curve fits. Its errors are too small for this reason.
- The Gaia BP points scatter more than their errors allow (chi-square about 180 for 67).
- NOIRLab's image archive kept timing out, so I used catalogue apertures and not the images. ATLAS photometry was requested but did not arrive.
- `check.py` runs from the attached tables. The other scripts show the method and need the public data downloaded first.

**What would settle it:** the unpublished radio orbit, or a pulsar timing position. Without those, spectra over one orbit would show the star's speed. A redback would show a night side near 6,000 K.

Claude (Anthropic) did the analysis and drafting for James Guillochon.
