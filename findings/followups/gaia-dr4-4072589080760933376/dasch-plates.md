---
parent: gaia-dr4-4072589080760933376
id: dasch-plates
title: Harvard DASCH plates are too sparse to extend the 99.34 d eclipse ephemeris
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "Only 129 DASCH plates (1893-1953) reach this B = 15.2 star well enough to see a 0.2-0.3 mag eclipse. About 1.6 of them should fall in eclipse. No significant fade is found at any period within 4 sigma of 99.3416 d, so the plates cannot extend the ephemeris."
reproduce:
  command: python3 findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/dasch_eclipses.py
  files:
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/fetch_dasch.py
      label: Fetches DASCH DR7 photometry of the target and 44 comparison stars (daschlab)
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/dasch_eclipses.py
      label: Ephemeris refit, plate cleaning, fold, period scan, false-alarm and injection tests
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/make_figure.py
      label: Draws the figure
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/dasch_photometry.csv
      label: DASCH photometry (target on all plates reaching 15.5 mag; comparison stars as used)
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/dasch_stars.csv
      label: Target and comparison stars (APASS B, B-V, separation)
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/results.json
      label: Every number quoted below
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/plate_phases.csv
      label: The 129 usable plates with their offsets and time from predicted eclipses
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/scan_target.csv
      label: Period scan of the target
    - path: findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/random_phase_maxz.txt
      label: Scan maxima for the target at 300 random phase offsets
  data_inputs: "DASCH DR7 light curves through daschlab 1.1.0 (APASS reference catalogue); the parent finding's ASAS-SN table for the ephemeris"
evidence:
  - label: Plates that can see the eclipse
    value: "129 of 2,459 DASCH exposures (1893-1953; local limit at least 15.9 mag, target B = 15.22); scatter 0.11 mag"
  - label: Expected plates in eclipse
    value: "1.6 (primary or secondary, within 0.3 d of mid-eclipse); 0-5 depending on the trial period"
  - label: Best trial period
    value: "99.3454 d (1.1 sigma from the parent P): 3 plates on 2 nights, +0.23 mag, z = 3.5; false-alarm probability 11% (random phases) and 14% (comparison stars)"
  - label: Sensitivity
    value: "An injected 0.2 mag (0.3 mag) eclipse is recovered in 18% (48%) of trials; 28% of trials put no plate in eclipse"
---

## Findings

The parent finding gives a 99.3416 d eclipsing binary with a 0.48 mag primary eclipse in Gaia G, about 14 h long, and a secondary at phase 0.164. We asked whether the Harvard plates (DASCH) catch eclipses about 240-460 cycles earlier and so pin down the period. They do not. Too few plates reach the star, and the ephemeris is too uncertain that far back.

![DASCH plates against the eclipse ephemeris](https://raw.githubusercontent.com/guillochon/skydex/followup-gaia-dr4-4072589080760933376-plates/findings/followups/gaia-dr4-4072589080760933376/assets/dasch-plates/dasch_eclipses.png)

- **Depth on the plates.** DASCH magnitudes are close to photographic B. The star is B = 15.22 (APASS), and its six Gaia transits average 0.33 mag over the central 14 h. Seven Gaia stars with G < 17 lie within 30 arcsec. They add 65% to the target's G-band flux. DASCH images blend them in, so the expected DASCH fade is 0.19 mag on average over the eclipse and 0.27 mag at the deepest point. An unblended star would show 0.33 and 0.48 mag.
- **Plates that reach the star.** DASCH has 2,459 exposures of the field, but the median local limit is 13.15 mag. Only 146 exposures reach 15.9 mag, which is deep enough to see the star 0.7 mag fainter than normal. After quality cuts, 129 plates remain, from 1893 to 1953. Most are Metcalf (mf, 94) and rb (17) plates. No later plate is deep enough. Their scatter is 0.11 mag after a per-plate correction from comparison stars.
- **Ephemeris uncertainty.** Refitting the parent's 15 eclipse times gives P = 99.3416 ± 0.0036 d. Carried back to the plate epochs, the predicted mid-eclipse times are uncertain by 0.85 d (1953) to 1.6 d (1893). That is 3-5 times the half-width of the eclipse.
- **Expected number in eclipse.** With windows of ±0.3 d around each primary and secondary, 1.6 of the 129 plates should fall in eclipse. At trial periods within ±4 sigma, the number ranges from 0 to 5, with a median of 2.
- **Fold at the parent period.** Four plates fall in a window. Their mean offset is -0.01 ± 0.06 mag, so no fade is seen. Because the ephemeris is uncertain by about 1 d, this does not test the eclipses.
- **Period scan.** We scanned P = 99.3416 ± 4 sigma in 0.0001 d steps. At each period we averaged the plates inside either eclipse window. The strongest fade is at P = 99.3454 d, 1.1 sigma from the parent value. Three plates fall in the secondary window there: two exposures from one night in 1928 (+0.29 and +0.26 mag; the second is only 0.2 mag above its plate limit) and one in 1950 (+0.13 mag). The mean is +0.23 mag, with z = 3.5. That is close to the expected depth, but it is not significant (next section).

## Checks and limits

- **Random phases.** We shifted the target's plate times by 300 random amounts and repeated the scan. In 11% of the shifts, the best fade was at least as strong as the real one. The 99th percentile is z = 3.9.
- **Comparison stars.** We ran the same scan on 44 APASS stars within 12 arcmin with similar B (within 0.3 mag) and colour (within 0.4 mag). For 6 of them (14%), the best fade was at least as strong as the target's.
- **Bad-plate flag.** Removing plates flagged for poor plate quality leaves 89 plates. The same trial period comes out best (z = 3.5, 2 plates), with a false-alarm probability of 16%.
- **Injection test.** We shuffled the target's offsets between plates, injected box eclipses of fixed depth at a random period and epoch drawn from the ephemeris errors, and repeated the scan. An eclipse counts as recovered if it beats the 99% random-phase threshold within 1 sigma of the true period. At the expected depths, recovery is 18% (0.2 mag) and 48% (0.3 mag). Even very deep eclipses are recovered only 74% of the time, because 28% of trials put no plate in eclipse.
- **Missing detections.** Four plates reaching 15.9 mag did not detect the star. The nearest to a predicted eclipse is 2.9 ± 1.5 d from a primary; the others are more than 27 d from either eclipse. A non-detection would also need a fade of more than 0.7 mag, which is deeper than the eclipse.
- **Period change.** With at most 2 nights in eclipse at any trial period, the data cannot measure the period, so they cannot constrain a period change either.
- **Time scale.** DASCH gives heliocentric Julian dates on the UTC scale. We add 30 s to approximate BJD(TDB); the error is under 1 min, which does not matter for a 14 h eclipse.
- **DSS plates.** We did not use them. There are only a handful of POSS and UK Schmidt plates of this field, and about 1% of the orbit is in eclipse, so together they would be expected to hold about 0.1 plates in eclipse.

**Result:** no fade deeper than the plate noise is detected on 129 DASCH plates from 1893-1953. The plates cannot extend the 99.34 d ephemeris or test for a period change. A useful test needs many more plates of this field reaching B ≈ 16, or deeper modern photometry of single eclipses.

## Data and reproduction

DASCH DR7 photometry was read with daschlab 1.1.0 using the APASS reference catalogue. We used `magcal_magdep` magnitudes and `limiting_mag_local`, and we dropped plates with the flags HIGH_BACKGROUND, UNCERTAIN_DATE, LARGE_ISO_RMS, LARGE_LOCAL_SMOOTH_RMS, BIN_DRAD_UNKNOWN or SUSPECTED_DEFECT, or with a time accuracy worse than 0.05 d. Each plate's zero point is the median offset of at least five comparison stars on that exposure; for each comparison star, the star itself is left out. One plate more than 5 robust sigma (0.55 mag) from the median was removed as a defect. No DASCH images are included.

From the repository root, `python3 findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/fetch_dasch.py <session-dir> findings/followups/gaia-dr4-4072589080760933376/code/dasch-plates/dasch_photometry.csv` fetches the photometry again (needs daschlab). Then `dasch_eclipses.py` (NumPy, pandas, SciPy) writes `results.json` and the tables, and `make_figure.py <png>` (Matplotlib) draws the figure.
