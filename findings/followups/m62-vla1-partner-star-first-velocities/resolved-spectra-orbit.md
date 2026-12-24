---
parent: m62-vla1-partner-star-first-velocities
id: resolved-spectra-orbit
title: "The partner star moves: Hubble spectra and MUSE point to a 1.207-day orbit"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: "Public Hubble spectra that resolve the star show it moving. With re-extracted MUSE data they favour a 1.2074-day orbit of about 100 km/s. A white dwarf or neutron star fits most easily; a black hole needs a nearly face-on orbit."
reproduce:
  command: python3 findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/orbit_fit.py tight 300
  files:
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/orbit_fit.py
      label: Period search and shuffle test (options tight, wide or paper; about a minute)
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/stis_velocities.csv
      label: Hubble STIS velocities of the partner star
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/muse_velocities.csv
      label: MUSE velocities from two extractions, beside the finding's values
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/stis_control_stars.csv
      label: STIS velocities of the target (row 891) and five other stars in the slit
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/stis_velocities.py
      label: STIS velocity measurement (uses the other rv, absv, diffrv and slit files here)
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/muse_ext.py
      label: MUSE extraction with stars fixed at Hubble positions
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/muse_rv.py
      label: MUSE velocities from the calcium triplet
    - path: findings/followups/m62-vla1-partner-star-first-velocities/code/resolved-spectra-orbit/muse_injection.py
      label: Fake-star test
  data_inputs: "HST GO-14086 STIS G430L and target peak-ups (MAST); MUSE cutouts from the ESO archive; Hubble Source Catalog v3; Gaia DR3; PHOENIX model spectra; velocity table from doi:10.5281/zenodo.25104169"
images:
  figure: findings/followups/m62-vla1-partner-star-first-velocities/assets/resolved-spectra-orbit/orbit.webp
  figure_caption: "(a) STIS velocities of the partner star and five other stars in the same slit. (b) Joint period search. (c) STIS and MUSE velocities folded at 1.2074 days."
evidence:
  - label: Motion seen by Hubble
    value: "chi-squared 88 for a constant star (10 visits); 4-8 for five other stars in the slit"
  - label: Best period
    value: "1.20740 +/- 0.00006 d (circular orbit); next best is worse by 20 in chi-squared"
  - label: Chance of a fit this good
    value: "1 of 2,000 with the Hubble visits shuffled; 8 of 2,000 with the MUSE nights shuffled"
  - label: Velocity amplitude
    value: "103 +/- 10 km/s (95%: 84-125); blending can make it too low"
  - label: Smallest companion mass
    value: "0.4, 0.5 or 0.7 solar masses for a 0.3, 0.5 or 0.8 solar-mass star"
  - label: Tilt needed for a 5-10 solar-mass black hole
    value: "about 11-24 degrees from face-on; 2-5% of random orbits"
---

## Findings

The star is really moving. The Hubble spectra behind the unpublished velocity curve of Britt et al. (2017) are now public (programme GO-14086, 2016), and they separate the star from its bright neighbour. Together with MUSE they favour a period of 1.2074 days. The motion is firm. The period is a strong candidate that still needs a dedicated test.

![Hubble velocities, period search and folded orbit.](findings/followups/m62-vla1-partner-star-first-velocities/assets/resolved-spectra-orbit/orbit.webp)

### Hubble spectra

- **Which star.** The pattern of stars along the slit matches the Hubble catalogue to a fraction of a pixel and puts the partner star at detector row 891. The archive's automatic spectra are of a brighter star about 8 arcsec away, so they should not be used for this object.
- **Usable visits.** Ten of 13. In the first three, the slit was about 0.15 arcsec off the star.
- **Result.** The velocity swings by about 300 km/s within days. A constant star gives χ² 88 for 9 degrees of freedom. Five other stars in the slit give 4–8.
- **Two parts of the spectrum agree.** The blue calcium lines and the redder metal lines share no pixels, and their velocities correlate at 0.73. Two comparison stars give 0.14 and 0.20.
- **A trap.** My first templates were made from the star's own spectra. They locked on to fixed detector noise and made the star look constant. The final velocities use model spectra.

### MUSE again

- **The motion is larger than first reported.** I re-extracted the cubes with stars fixed at Hubble positions. Bright stars hold steady to 1–3 km/s, while the partner star ranges from about −190 to +60 km/s. The finding's range was 88 km/s. Light from close neighbours probably diluted those values.
- **The "faulty" exposure fits.** The finding set aside MJD 58254.30. It gives +33 to +46 km/s here, near the top of the orbit.
- **The finding's amplitude limit does not apply.** Its limit of 50–72 km/s covers periods of 1.5–4.5 days and uses the diluted velocities. Shorter periods were not searched.

### Orbit

| MUSE velocities joined with STIS | Best period, 0.8–20 d | χ² | Next best |
|---|---|---|---|
| New, tight fit (13 nights) | 1.20739 d | 24.1 | 43.7 |
| New, wide fit (16 nights) | 1.20739 d | 44.5 | 64.3 |
| The finding's own table (13 nights) | 1.20739 d | 32.6 | 33.2 |

- **Orbit.** Period 1.20740 ± 0.00006 d and amplitude 103 ± 10 km/s, for a circular orbit. Greatest recession is at MJD 58068.40 ± 0.02 (barycentric). The mass function is about 0.13 solar masses.
- **Chance.** With the tight fit, shuffles match the data in 1 of 2,000 trials (Hubble visits) and 8 of 2,000 (MUSE nights). The wide fit gives 3 and 21 of 1,500. I tried four extractions, so the true odds are somewhat worse.
- **One data set is not enough.** Hubble alone allows many periods near 1.2 days, and 12% of shuffles do as well. MUSE alone is not significant.
- **Controls.** Four crowded stars with noisy MUSE velocities do not give this period when paired with the Hubble data.
- **Fake stars.** Ten constant fakes that could be measured scatter by 6–49 km/s, against about 80 for the real star. Moving fakes return 4–95% of their true amplitude. Blending therefore hides motion, and the real amplitude may be higher.

### What the companion could be

The minimum companion mass is 0.4–0.7 solar masses, for a star of 0.3–0.8. If orbits are randomly tilted, the share that would show this amplitude is:

| Companion | Tilt needed (0.5 solar-mass star) | Share of orbits |
|---|---|---|
| White dwarf, 0.8 solar masses | 39–68° | 41% |
| Neutron star, 1.4 | 27–43° | 16% |
| Black hole, 5 | 15–23° | 4% |
| Black hole, 10 | 12–17° | 3% |

- **Filling its Roche lobe.** At this period a star of 0.3–0.8 solar masses fills its lobe at 1.5–2.05 solar radii. The finding estimates 2.3–3.5. The star is therefore probably at or near filling its lobe, which suits steady mass transfer.
- **Black hole.** Not excluded, but it needs a nearly face-on orbit. The steady, faint X-rays already led Oh et al. (2020) to suggest a neutron star. The radio brightness is still the main argument for a black hole (Chomiuk et al. 2013).
- **Judgment, not measurement.** Roughly 45% neutron star, 40% white dwarf and 15% black hole.

### Limits

- The Hubble zero point is about 105 km/s higher than MUSE's. A 0.03–0.04 arcsec centring offset could cause this, but I have not shown that it does. Each instrument has its own free zero point in the fit.
- Two other extractions do not recover the period. One used very faint catalogue stars and left only nine usable nights. The other left out stars that blend with the target. Single MUSE exposures in the tight fit also scatter by tens of km/s within a night, so I added 22 km/s of night-level error.
- No photometric period was found. The 2004 Hubble images show a 0.06 mag fade in 3.4 hours (Chomiuk et al. 2013), too short to test a 1.2-day orbit. The source catalogue lists no later photometry of this star.
- I found no newer public MUSE data. The radio and X-ray evidence here comes from published papers; I did not re-reduce it.

### What would settle it

- **Velocities.** Eight to ten resolved spectra over five nights with MUSE narrow-field mode or Hubble. Five orbits take 6.04 days, so nightly visits shift by about 0.17 in phase and cover the orbit.
- **Tilt.** Hubble imaging about every two hours for 1.2 days. A stretched star should vary twice per orbit, every 0.604 days, and the size of that change gives the tilt.
- **Publication** of the original team's velocities would test the period at once.

Claude did the analysis and drafting for James Guillochon. This has not been independently reviewed.
