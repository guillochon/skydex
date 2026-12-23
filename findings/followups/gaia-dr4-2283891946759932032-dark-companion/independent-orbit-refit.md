---
parent: gaia-dr4-2283891946759932032-dark-companion
id: independent-orbit-refit
title: "The heavy companion survives an independent refit: about 7 solar masses, and more than 3.9"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-23
summary: "New code, the raw Gaia DR4 data and newly tied Pan-STARRS1 and ZTF positions give a companion of 7.2 solar masses (5.2-10.5; 97.5% above 3.9). Its light cannot come from normal stars. No spectrum was found; velocities are still needed."
reproduce:
  command: python3 findings/followups/gaia-dr4-2283891946759932032-dark-companion/code/independent-orbit-refit/combined.py all
  files:
    - path: findings/followups/gaia-dr4-2283891946759932032-dark-companion/code/independent-orbit-refit/combined.py
      label: Main fit (run from its own folder; options all, gaia or theirs; one to two minutes)
    - path: findings/followups/gaia-dr4-2283891946759932032-dark-companion/code/independent-orbit-refit/season.csv
      label: Season-mean positions of the target and control stars
    - path: findings/followups/gaia-dr4-2283891946759932032-dark-companion/code/independent-orbit-refit/injections.csv
      label: Simulated orbits and the masses recovered from them
    - path: findings/followups/gaia-dr4-2283891946759932032-dark-companion/code/independent-orbit-refit/epoch_astrometry_raw.csv
      label: Gaia DR4 epoch astrometry as served by the archive
  data_inputs: "Gaia DR4 epoch astrometry and source table (ESA); Pan-STARRS1 DR2 detections (MAST); ZTF light-curve service (IRSA); 2MASS and CatWISE (VizieR)"
images:
  figure: findings/followups/gaia-dr4-2283891946759932032-dark-companion/assets/independent-orbit-refit/refit.webp
  figure_caption: "Left: season-mean positions from the new reduction, with the best orbit. Middle: companion mass. Right: predicted velocity change from 2027.0, with 120 allowed orbits."
evidence:
  - label: Companion mass, all data
    value: "7.2 solar masses (68%: 5.2-10.5); 97.5% above 3.9"
  - label: Companion held at 3 or 2 solar masses
    value: "chi-squared worse by 7.4 or 19.6"
  - label: Injected companions of 2 solar masses or less
    value: "0 of 106 with a lower limit as high as this star's"
  - label: Normal stars as the companion
    value: "ruled out: a close pair makes a photocentre orbit at least 2.4 times too small"
  - label: Best velocity test
    value: "2027.0 and 2028.5: 17 km/s expected (5-33)"
---

## Findings

The result holds. I refitted the orbit with new code, starting from the raw Gaia DR4 file and random orbits. The companion comes out at 7.2 solar masses (68% range 5.2–10.5), with a 97.5% lower limit of 3.9. The finding gave 7.9 (5.6–11.7) and 4.3. This is still a candidate, because no velocity has been measured.

![Season positions, companion mass and predicted velocity.](findings/followups/gaia-dr4-2283891946759932032-dark-companion/assets/independent-orbit-refit/refit.webp)

### Orbit

- **The Gaia signal is real.** Single-star χ² is 1,234 for 75 transits. Curves of order 2, 3 and 4 reach 162, 106 and 93. In 13 comparison stars, a third-order curve gains at most 12.
- **The path turns over like an orbit.** With the ground positions added (99 values), the orbit reaches χ² 95. Smooth curves of order 4, 5 and 6 reach 162, 150 and 128.
- **The ground positions are a new reduction.** I tied 1,173 ZTF and 57 Pan-STARRS1 exposures to nearby Gaia stars and applied the same steps to control stars. Control season means scatter by about 3.5 mas in ZTF and 7–9 mas in Pan-STARRS1.
- **The two reductions agree.** My sampler run on the finding's own ground table gives 7.9 (5.6–11.9), matching its answer. The finding's script also reproduces its published numbers.

### Does the mass depend on the assumptions?

| Fit | Median mass | 97.5% lower limit |
|---|---|---|
| All data | 7.2 | 3.9 |
| Gaia alone | 15.6 | 4.3 |
| Gaia + ZTF | 6.8 | 3.6 |
| Gaia + Pan-STARRS1 | 10.1 | 4.6 |
| Ground errors doubled | 8.2 | 3.9 |
| Scan-angle and colour terms left free | 7.9 | 4.1 |
| Prior favouring round orbits | 6.6 | 3.8 |
| Without the first year of Gaia | 7.6 | 3.3 |
| Without Gaia after 2019.6 | 7.4 | 3.2 |
| Odd transits only | 5.9 | 2.8 |
| Even transits only | 9.0 | 4.0 |

All masses are in solar masses. Every fit includes a free extra Gaia noise term, about 0.15 mas. An earlier Gaia-only run with long-tailed errors gave a limit of 3.9.

I also fitted 178 simulated orbits with periods of 5–12 years and periastron between 2019.4 and 2020.6. Of 106 with true masses of 1–2, none gave a lower limit as high as 3.9; the highest was 2.1. At 3 solar masses, 1 of 36 did. The true mass fell below the 97.5% limit in 9 of 178 (5%), so the limit is slightly too tight.

### Is it dark?

- **Normal stars fail.** Any light from the companion shrinks the motion Gaia sees. The best close pair of ordinary dwarfs, each no brighter than the visible star, gives an orbit at least 2.4 times too small (97.5% limit). A single dwarf does worse.
- **The colours show one star.** From g to W2, the target matches field stars of the same Gaia colour to within 0.1 mag, or 1.8 times their scatter. Its brightness is also normal for a dwarf. There is no infrared excess.
- **No neighbour is involved.** Gaia lists nothing within 35 arcsec and flags no blended or double-peaked transits.
- **A pair of compact objects is still possible.** The chance that the mass is below 4.4, the most that two neutron stars of 2.2 each could reach, is about 6%. Ultraviolet data cannot test for a white dwarf behind this much dust.

### Other data searched

I found no spectrum in the Keck (HIRES, LRIS, ESI, DEIMOS), ESO, CADC or APOGEE archives. SIMBAD was unavailable. The star is too faint for a Gaia velocity. The Legacy Survey viewer lists no DECam or northern survey images here, and CADC lists no CFHT image. Old plates would fix the proper motion to about 2 mas/yr at best, against 0.3 mas/yr now, so I did not measure them. I did not measure ATLAS images.

### The velocity test

- **Best dates:** take the first spectrum around January 2027 and the second around mid-2028. The expected change is 17 km/s (68% range 5–33), with a 9% chance of less than 3 km/s.
- **Earlier look:** by mid-2027 the change should be about 10 km/s (3–19).
- **What would kill it:** five spectra, one every six months from 2027.0 to 2029.0, that stay within 5 km/s. The orbit predicts that only 3% of the time.
- **What would confirm it:** velocities that follow this orbit with one set of lines. Velocity size alone does not measure the mass, because the orbit is seen fairly face-on. It must be fitted together with the positions.

A precision of 1–2 km/s is enough.

## Caveats

- My first fit assumed no offset between ZTF and Gaia. The control stars showed a shared offset of 12 mas in right ascension, so I corrected it after seeing the result. The median rose from 6.2 to 7.2 and the limit from 3.5 to 3.9.
- I also replaced my first brightness prior after comparing the star with field stars of the same colour.
- Both analyses share the Gaia transits, which carry most of the evidence. An unknown Gaia error in this star would affect both.
- Claude did the analysis and drafting under James Guillochon's direction.
