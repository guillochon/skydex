---
parent: gaia-dr4-4404112795931977984
id: century-plates
title: "Harvard and POSS-I plates show one faint episode in mid-1950; no long-term dimming from 1907 to 2026"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "Three Harvard plates and both POSS-I plates show the star 0.6 to over 1.6 mag faint in April-August 1950. Its 37 arcsec neighbour stays normal. Outside 1950 there is no trend (-0.08 +/- 0.12 mag/century) and no drop deeper than 0.5 mag in 4,183 points from 2014-2026."
evidence:
  - label: Data checked
    value: "DASCH Harvard plates 1907-1979 (105 points after cuts, 8 comparison stars); DSS POSS-I O/E 1950, SERC-I 1981, SERC-ER 1992, POSS-II J 1994; ASAS-SN V/g 2014-2026; ZTF g/r 2018-2025"
  - label: 1950 episode
    value: "Not detected on 1950-06-05 (plate limit 1.66 mag below normal); POSS-I 1950-06-17 B 0.61 +/- 0.17 and R 0.56 +/- 0.13 mag faint; 0.62 mag faint on 1950-08-02; normal on 1949-08-25 and 1950-08-15"
  - label: Chance level
    value: "All 3 anomalies on the star's 80 deep Harvard plates fall within 0.26 yr; for random plates the chance is 0.7%. Comparison stars: 7 anomalies on 804 deep plates, at most 2 per star"
  - label: Long-term limits
    value: "DASCH trend -0.08 +/- 0.12 mag/century (1907-1979); later minus earlier half -0.005 +/- 0.041 mag; DSS 1981-1994 within 0.05 mag of normal (errors 0.05-0.06)"
  - label: Modern data
    value: "No point more than 0.5 mag faint in 4,183 ASAS-SN and ZTF points; the faintest 30-day medians are 0.15-0.22 mag below each band's median"
reproduce:
  command: "python3 findings/followups/gaia-dr4-4404112795931977984/code/century-plates/make_figure.py"
  files:
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dasch_fetch.py
      label: DASCH light curves of the star, 8 comparison stars and the 37 arcsec neighbour (daschlab, APASS refcat)
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dasch_analysis.py
      label: Quality cuts, ensemble zero-point, fade and dip searches, trend, injection test, deep-plate anomaly census, 1950 plate table
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dasch_cutouts.py
      label: DASCH cutouts of four RB plates for the figure (not committed)
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dss_plates.py
      label: DSS plate photometry calibrated on Gaia DR3 synthetic photometry, with proper motion to the plate epoch
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/modern_lc.py
      label: ASAS-SN Sky Patrol V3 and ZTF light curves, 30-day medians
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/make_figure.py
      label: Century light-curve figure
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dasch_lightcurve.csv
      label: DASCH points after cuts and zero-point correction (star and comparison stars)
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dasch_summary.json
      label: DASCH statistics, searches, injection results, anomaly census and the 1949-1951 plate table
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dss_plates.csv
      label: DSS plate magnitudes
    - path: findings/followups/gaia-dr4-4404112795931977984/code/century-plates/modern_binned.csv
      label: ASAS-SN and ZTF 30-day medians
  data_inputs: "DASCH (daschlab 1.1), STScI and ESO DSS cutout servers, Gaia DR3 TAP, ASAS-SN Sky Patrol V3, IRSA ZTF light-curve service"
---

## Findings

The question was whether the dust around this K7 dwarf ever blocks its light. An occultation would show as a dip; a growing dust screen would show as a slow fade. The star is faint for the Harvard plates: APASS B = 15.1, while the median local plate limit at its position is 12.7. We used only plates whose local limit is at least 0.5 mag fainter than each star, so that a faint state can be seen. Gaia DR3 has no synthetic photometry for this star, so for the DSS plates its normal B, R and I come from Gaia G and BP−RP through a colour relation fitted to 105-121 field stars (scatter 0.008-0.023 mag).

![Century light curve](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/gaia-dr4-4404112795931977984/assets/century-plates/century_lightcurve.png)

- **One faint episode, in 1950.** The star was normal on 1949-08-25. From late April to early August 1950 it was faint on every Harvard plate deep enough to tell, and on both POSS-I plates:
  - 1950-04-29, RB plate: 0.96 mag faint. DASCH flags this measurement as a possible plate defect, and the neighbour also reads 0.54 mag faint, so this plate is weak evidence.
  - 1950-06-05, RB plate: not detected. The plate reaches 1.66 mag below the star's normal brightness, and all 8 comparison stars and the 37″ neighbour are detected on it. The star was more than 1.6 mag fainter than normal.
  - 1950-06-17, POSS-I: 0.61 ± 0.17 mag faint in B (103a-O) and 0.56 ± 0.13 mag faint in R (103a-E), on two plates taken the same night. On each plate the star is fainter than every comparison star's leave-one-out residual (18 and 10 stars). The two depths agree within errors, so the dimming was close to grey.
  - 1950-08-02, RB plate: 0.62 mag faint. This point passes every quality cut; the neighbour reads normal (+0.01 mag).
  - 1950-08-15, AM plate: normal (+0.02 mag).
  
  So the star was faint for at least 58 days (June 5 to August 2) and possibly 95 days (from April 29). It had recovered by August 15. Its depth changed from more than 1.6 mag to about 0.6 mag within 12 days. No deep Harvard plate covers September 1949 to April 1950, so the start is not constrained better than that.
- **The 1950 points are not ordinary plate scatter.** We took every plate at least 1.0 mag deeper than a star on which at least 3 other stars are detected. We counted the plates on which the star is missing or more than 0.5 mag faint, with all DASCH flags ignored. The 8 comparison stars have 7 such plates out of 804 (0.9%), at most 2 for any one star. The target has 3 out of 80, against 0.7 expected; the chance of 3 or more is 3.4%. All three of the target's fall within 0.26 yr of each other. If three of its 80 deep plates were picked at random, they would fall that close together 0.7% of the time. The POSS-I plates are an independent survey, scanner and calibration, and they fall inside the same 0.26 yr.
- **No long-term fading.** After the cuts, 105 DASCH points remain from 1907 to 1979, mostly 1930-1949 (67) and 1970-1979 (27). Their robust scatter is 0.165 mag. Seven usable comparison stars give 0.124-0.152 mag; the eighth has only 3 points. The linear trend is −0.08 ± 0.12 mag per century; the seven usable comparison stars give −0.11 to +0.15 mag per century. The median after 1946.4 minus the median before is −0.005 ± 0.041 mag. No 1-yr or 5-yr bin is more than 0.1 mag faint and 3σ significant. The 1950-1954 bin is 0.10 ± 0.08 mag faint (5 points); only two 1950 points pass the cuts, so this test barely sees the episode. The DSS plates from 1981, 1992 and 1994 are within 0.05 mag of normal in I, R and B, with errors of 0.05-0.06 mag.
- **No deep dips now.** ASAS-SN (V 2014.3-2018.7, 611 points; g 2018.0-2026.7, 2,938 points) and ZTF (g 312 and r 322 points, 2018.2-2025.6) have no point more than 0.5 mag below each band's median. Robust scatter is 0.046-0.070 mag, which includes the 1.98 d spot modulation (0.11 mag in Gaia G). The faintest 30-day medians are 0.15 mag (ZTF r) to 0.22 mag (ZTF g). An event like 1950 has not recurred in the past 12 years at that cadence.

## Checks and limits

- **Neighbour.** APASS J154750.2−012949 (B = 15.8) lies 37″ west. On the two RB plates with the deepest 1950 measurements, it is detected at +0.24 and +0.01 mag from its median, so the field was not lost. Its 1950-06-05 detection carries DASCH's suspected-defect flag. The plate thumbnails in the figure show the target brighter than the neighbour in 1949, missing on 1950-06-05, and about as bright as the neighbour on 1950-08-02.
- **Cuts and calibration.** The quality cut drops daschlab's standard rejections and blend, defect and multiple-exposure flags; the meteor cameras (> 700″/mm) are also dropped. The results barely change with the loose cut (blend flags kept), the strict cut (plates of poor quality also dropped), no ensemble zero-point, or no depth limit (141 points to 1989.5, trend −0.05 ± 0.11 mag per century). The anomaly census ignores flags, so it is the same in every version.
- **DSS photometry.** We used an 8″ aperture and calibrated against isolated stars within 1.5 mag of the target, using a BP−RP colour term. The comparison stars span BP−RP 0.76-1.72; the target is 1.76. All Gaia positions were moved to the plate epoch; the star moves 2.6″ between 1950 and 2016. The measured centroids are within 0.35″ of the predicted positions. A 6″ aperture gives 0.57 ± 0.13 (B) and 0.44 ± 0.21 mag (R) faint on POSS-I. All DSS plates are near saturation at the star (peak 0.86-0.99 of the plate maximum), and so are the calibration stars.
- **Sensitivity.** The Harvard sampling is sparse: 105 points, and none from 1952 to 1967. We injected box-shaped fades at 397 start dates from 1886 to 1985. A 0.3 mag fade lasting 10 years is recovered at 91% of the 129 start dates with at least 10 points inside it, and at 31% of all start dates. A 0.3 mag fade lasting 3 years is recovered at 71% of the 61 well-sampled start dates. Fades of 0.1 mag are not detectable. Most single-season events like 1950 would be missed: the 1950 episode is seen because the Harvard RB patrol happened to observe this field often that year.
- **Interpretation.** These data cannot tell occultation by circumstellar dust from other causes of a months-long fade. A spot cycle cannot produce more than 1.6 mag in B. Eclipses by a close companion would repeat and would show in the 4,183 modern points. Passbands differ: DASCH and POSS-I O are photographic B, POSS-I E is near R, and the modern data are V, g and r.
- **Prior work.** The Skydex page lists no plate photometry. The description of a Zenodo deposit for a Research Note on this star ([10.5281/zenodo.24047563](https://doi.org/10.5281/zenodo.24047563)) mentions "aperiodic dimmings" and lists ZTF and ASAS-SN light curves, not plates.

## Data and reproduction

Run the scripts in `code/century-plates/` in this order: `modern_lc.py`, `dasch_fetch.py` (about 10 minutes), `dasch_analysis.py`, `dss_plates.py`, `dasch_cutouts.py`, `make_figure.py`. Each script's docstring gives its `uv run` line. The checks run as `DASCH_CUT=loose`, `DASCH_CUT=strict`, `DASCH_RAW=1` or `DASCH_DEPTH=0.0 python dasch_analysis.py`, and write `dasch_summary_<check>.json`. The raw DASCH light curves, the DASCH cutouts and the DSS images are downloaded again and not committed; the DSS images are licensed CC BY-NC-SA 4.0. [1949-1951 plate table and statistics (JSON)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dasch_summary.json) · [DASCH light curve (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dasch_lightcurve.csv) · [DSS plate photometry (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/gaia-dr4-4404112795931977984/code/century-plates/dss_plates.csv)
