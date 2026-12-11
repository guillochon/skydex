---
parent: tic-369602295-eclipses
id: dasch-plates
title: "Harvard plates 1889-1989 catch the predicted eclipse on only a few nights; no eclipse seen, and P = 1050.340-1050.372 d is excluded"
kind: precovery
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "1,049 DASCH plates (1889-1989, scatter 0.095 mag) were folded on the 1050.4 d ephemeris. No plate falls within 1 d of eclipse at the best period. Three plates on two nights exclude P = 1050.340-1050.372 d; no historical eclipse is detected."
reproduce:
  command: cd findings/followups/tic-369602295-eclipses/code/dasch-plates && uv run --no-project --with daschlab,psutil,matplotlib python dasch_eclipse_search.py && python make_figure.py
  files:
    - path: findings/followups/tic-369602295-eclipses/code/dasch-plates/dasch_eclipse_search.py
      label: DASCH download (daschlab), cleaning, ephemeris fit, period scan, stacks, comparison-star controls
    - path: findings/followups/tic-369602295-eclipses/code/dasch-plates/make_figure.py
      label: Figure
    - path: findings/followups/tic-369602295-eclipses/code/dasch-plates/results.json
      label: Every number quoted here
    - path: findings/followups/tic-369602295-eclipses/code/dasch-plates/dasch_target.csv
      label: Cleaned DASCH photometry of the target (1,049 plates, BJD_TDB, residuals)
    - path: findings/followups/tic-369602295-eclipses/code/dasch-plates/dasch_comparisons.csv
      label: Cleaned DASCH photometry of the 10 comparison stars
    - path: findings/followups/tic-369602295-eclipses/code/dasch-plates/period_scan.csv
      label: Fitted eclipse-depth scale A(P) and errors on the period grid
    - path: findings/followups/tic-369602295-eclipses/code/dasch-plates/in_eclipse_plates.csv
      label: The 10 plates that fall near a predicted eclipse for some allowed period
  data_inputs: "DASCH DR7 (Harvard College Observatory plates) via daschlab 1.1.0, APASS reference catalogue"
evidence:
  - label: Plates
    value: "1,049 good DASCH plates of the target, 1889.6-1989.7 (1,882 before the standard daschlab quality cuts); B ≈ 12.55"
  - label: Plate scatter
    value: "0.095 mag (robust) for the target; 0.095-0.130 mag for 10 comparison stars of B 11.6-13.6 within 15 arcmin"
  - label: Expected signal
    value: "Eclipse depth 0.17 mag at centre, > 0.1 mag only within ±0.5 d. Expected number of plates within ±0.5 d of an eclipse: 1.0; within ±1 d: 2.0"
  - label: Ephemeris back to 1889
    value: "Fit to the three eclipse times: P = 1050.409 ± 0.045 d (errors scaled ×3.3 for χ² = 11.0, 1 dof). Mid-eclipse uncertainty 2.05 d at 1889 (46 cycles back) and 0.49 d at 1989 (11 cycles back)"
  - label: At the best-fit period
    value: "No plate falls within 1 d of a predicted eclipse. The plates cannot test P = 1050.41 d"
  - label: Excluded periods
    value: "P = 1050.340-1050.372 d (3 plates on 1905-08-19 and 1928-08-21, residuals -0.011, -0.021, -0.080 mag where 0.17 mag is expected). Weaker: 1050.443-1050.455 d (one plate, 1928-08-18). Together 22% of the period prior"
  - label: Detection
    value: "None. Highest target signal 3.4σ (at P = 1050.223 d, outside the allowed range), below the 4.9σ that comparison stars reach by chance"
---

## Findings

The parent finding gives three eclipses (2017, 2020, 2023) and a period of 1050.4 d. We asked whether the Harvard plate archive (DASCH) could recover older eclipses and extend the ephemeris back about 30-45 cycles. The short answer is no. The plates are not dense enough. They do rule out part of the allowed period range.

**Feasibility.**
- The star is B ≈ 12.55 in APASS. DASCH has 1,882 measurements; 1,049 survive the standard daschlab rejections (high background, large residual rms, close to the plate limit, unknown astrometric bin). They span 1889.6-1989.7, with a gap from 1954 to 1970.
- The plate-to-plate scatter is 0.095 mag. Ten comparison stars of similar brightness give 0.095-0.130 mag. The eclipse is 0.17 mag deep at mid-eclipse, 0.11 mag at ±0.5 d and 0.015 mag at ±1 d (the TESS shape, assumed grey; ASAS-SN found 0.176 mag in g and 0.184 mag in V in 2017). One plate at mid-eclipse is therefore a 1.8σ signal.
- The eclipse covers 0.2% of the orbit. With 1,049 plates we expect 1.0 plate within ±0.5 d of an eclipse and 2.0 within ±1 d, summed over all 35 cycles covered.
- We fitted a linear ephemeris to the three eclipse times (ASAS-SN 2017, TESS 2020, ASAS-SN 2023). The times disagree slightly (χ² = 11.0 for 1 degree of freedom), so we scaled the errors by 3.3. This gives T0 = BTJD 2091.008 ± 0.016 and P = 1050.409 ± 0.045 d. The parent's 1050.38 d is within 1σ. Projected back, the mid-eclipse time is uncertain by 2.05 d in 1889, 1.34 d at 30 cycles back (1934) and 0.49 d in 1989. Over the whole plate era the uncertainty is about as large as, or larger than, the ±0.5 d half-width of the deep part of the eclipse, so we scanned the period.

**Period scan.** For each trial period from 1049.400 to 1051.400 d (step 0.001 d) we predicted the eclipse depth at every plate and fitted one scale factor A by least squares. A = 1 is the eclipse seen by TESS; A = 0 is no eclipse. Each plate series has its own zero point, so residuals are measured from the series median, with a per-series robust error. We dropped residuals larger than 0.5 mag (8 plates).
- **At the best period** (1050.409 d) no plate lies within 1 d of a predicted eclipse. The plates say nothing there.
- Within the 3σ range of the ephemeris (1050.276-1050.543 d), 34 of 268 trial periods put no plate within 1 d of an eclipse, and 126 put none within 0.5 d. A plate within 0.5 d occurs for 40% of the prior probability.
- **Excluded: P = 1050.340-1050.372 d.** At these periods three plates fall within 0.6 d of mid-eclipse: am3805 (1905-08-19), ax2788 and ax2789 (1928-08-21, two exposures one hour apart). The target was normal on all three. Its residuals were -0.011, -0.021 and -0.080 mag, where 0.17 mag is expected. The comparison stars on the same plates had median residuals of -0.034, +0.014 and +0.004 mag, so the plates are not faulty. Together the three plates rule out A = 1 at more than 3σ, from two nights 23 years apart.
- **Weaker exclusion: P = 1050.443-1050.455 d.** This rests on a single plate, ax2775 (1928-08-18), with residual -0.081 mag where 0.17 mag is expected (comparison stars +0.006 mag). One plate can be wrong, so treat this interval with caution.
- The two intervals hold 22% of the Gaussian period prior. The parent's own value, 1050.38 d, lies 0.010 d above the first excluded interval.

**Stack and control.** We also stacked all plates with each plate's expected depth averaged over the period prior. The target gives A = -1.5 ± 1.2: no constraint, because only about 4 plates carry any weight. To calibrate the significance we ran the same period scan on the 10 comparison stars. Their scatter in A/σA is 1.20, and 1.7% of their trial periods exceed 3σ (a Gaussian gives 0.13%). We used their tails as the thresholds: 3.3σ to exclude a period, 4.9σ to claim a detection. The target's largest signal anywhere on the grid is 3.4σ, at P = 1050.223 d, which is outside the allowed range and below the detection threshold. Within the allowed range the largest is 1.1σ.

**Check with a plate-by-plate correction.** Subtracting the comparison stars' median residual on each plate does not lower the target's scatter (0.096 mag on 1,026 plates). With that correction the scan excludes 12% of the 3σ range instead of 17%; neither choice gives a detection.

![DASCH eclipse search](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/tic-369602295-eclipses/assets/dasch-plates/dasch_eclipse_search.png)

*(a) DASCH residuals of the target; the dashed line is the eclipse depth. (b) Uncertainty of the back-projected mid-eclipse time against year; plate epochs are marked at the bottom. (c) Fitted depth scale A against trial period; grey is the 3σ range from the three known eclipses, orange marks excluded periods. Where no plate falls near an eclipse (around 1050.41 d) there is no curve. (d) The plates folded at P = 1050.356 d, inside the first excluded interval.*

## Limits

- DASCH cannot recover a historical eclipse of this star. A detection would need several plates inside the central ±0.5 d of one eclipse, and the archive has about one such plate in total.
- The exclusions assume the eclipse had the same depth and shape in 1905 and 1928 as in 2017-2023. If the occulter is a disk that changes, an absent eclipse on those nights would mean a shallower eclipse, not a wrong period.
- DASCH magnitudes are close to photographic B. We assumed the eclipse is grey, as the 2017 g and V depths suggest.
- DASCH plate times are taken as given and converted to BJD_TDB at the geocentre. Exposures were 60-120 min, small compared with the eclipse.
- Multiple plates from one night share conditions; the comparison-star thresholds partly absorb this. The 1050.443-1050.455 d exclusion rests on one plate.
- The best test of the period remains the predicted 2029-04-15 eclipse.

## Data and reproduction

Photometry is from DASCH Data Release 7 (Harvard College Observatory plate stacks), retrieved on 2026-12-10 with daschlab 1.1.0 against the APASS reference catalogue. The target is APASS J012658.7-473356, 0.1 arcsec from the Gaia position. The comparison stars are the 10 APASS stars with B between 11.3 and 14.0 within 15 arcmin. DASCH images are not redistributed here; the tables hold derived magnitudes only. Run the command above from the repository root; it caches the DASCH data in the system temporary folder and rewrites the tables, `results.json` and the figure.
