---
parent: asassn-21js-blue-photometry
id: century-plates
title: "Harvard and DSS plates, 1890-1997, show no clear earlier dimming of ASASSN-21js; a faint 1920s hint is not robust"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-10
summary: "228 DASCH plates (1890-1954) with 12 comparison stars and four UK Schmidt/AAO plates (1979-1997) show no clear dimming like the 2021 event (0.21 mag). A 0.1-0.3 mag faint state in 1920-1929 has a 7% chance level and fails a stricter plate cut."
evidence:
  - label: Data checked
    value: "DASCH narrow-field plates 1890-1954 (228 points, 12 comparison stars); DSS SERC-I 1979, SERC-QV 1987, SERC-ER 1991, AAO-R 1997; ASAS-SN Sky Patrol V3 2016-2026"
  - label: DASCH scatter
    value: "Robust scatter 0.143 mag; comparison stars 0.103-0.300 mag (median 0.128). No 1-yr bin is flagged as faint; the comparison stars have 13 of 262 bins flagged"
  - label: 1920s hint
    value: "5-yr medians 0.29 +/- 0.07 mag fainter (1920-1924, 8 plates) and 0.11 +/- 0.03 mag (1925-1929, 21 plates); chance 6.6%; not flagged when plates of poor quality are dropped"
  - label: DSS plates
    value: "Within 0.08 mag of normal on all four plates (errors 0.11-0.20 mag), relative to Gaia DR3 synthetic I, V and R"
  - label: Sensitivity
    value: "The 2021 profile injected at 397 epochs is recovered 18% of the time overall and 52% of the time where DASCH sampling is dense"
reproduce:
  command: "python3 findings/followups/asassn-21js-blue-photometry/code/century-plates/make_figure.py"
  files:
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/dasch_fetch.py
      label: DASCH light curves of the star and 12 comparison stars (daschlab, APASS refcat)
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/dasch_analysis.py
      label: Quality cuts, ensemble zero-point, event search, injection test
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/dss_plates.py
      label: DSS plate photometry calibrated on Gaia DR3 synthetic photometry
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/asassn_lc.py
      label: ASAS-SN Sky Patrol V3 light curve and 30-day medians
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/make_figure.py
      label: Century light-curve figure
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/dasch_lightcurve.csv
      label: DASCH points after cuts and zero-point correction (star and comparison stars)
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/dasch_summary.json
      label: DASCH statistics, bins, event search and injection results (adopted cut)
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/dss_plates.csv
      label: DSS plate magnitudes
    - path: findings/followups/asassn-21js-blue-photometry/code/century-plates/asassn_binned.csv
      label: ASAS-SN 30-day medians
  data_inputs: "DASCH (daschlab 1.1), STScI and ESO DSS cutout servers, Gaia DR3 TAP, ASAS-SN Sky Patrol V3"
---

## Findings

The question was whether ASASSN-21js stayed steady from 1890 to 1990, or whether it had dimmed before 2021. The star is bright enough for the plates. Its Gaia DR3 synthetic magnitudes are B = 13.16 and V = 12.91, and its DASCH median is 13.27 mag. The published analysis used ASAS-SN, AAVSO, LCOGT, TESS and WISE data, but no plates ([Pramono et al. 2024](https://doi.org/10.1051/0004-6361/202450288)). A SciX full-text search found no DASCH or plate photometry of this star.

ASAS-SN gives the size of the 2021 event. The g-band half-year median fell by **0.214 mag** in 2021.5-2022.0, from a 2018-2020 level of 12.986 with 0.019 mag scatter. It was still 0.033 mag below normal in late 2026.

![Century light curve](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/asassn-21js-blue-photometry/assets/century-plates/century_lightcurve.png)

- **DASCH, 1890-1954.** After the cuts below, 228 points remain on Harvard narrow-field plates (124 b, 86 mf, 17 a, 1 x). Each point uses the median offset of at least 3 of 12 comparison stars on the same plate as a zero-point. The comparison stars are APASS stars within 7.1′ with B 12.64-13.54 and B−V 0.22-0.68. The star's robust scatter is 0.143 mag; the comparison stars, measured the same way against each other, give 0.103-0.300 mag (median 0.128). Points more than 0.3 mag fainter than normal make up 4.8% for the star and 0.9-9.5% for the comparison stars (median 2.7%).
- **No single faint year.** We flag a 1-yr bin if its median is more than 0.1 mag fainter than normal and more than 3σ. None of the star's 17 bins is flagged. The comparison stars have 13 of 262 bins flagged (5.0%).
- **A possible fainter state in the 1920s.** With 5-yr bins, two of the star's 12 bins are flagged. In 1920-1924 the star is 0.29 ± 0.07 mag fainter (8 plates), and in 1925-1929 it is 0.11 ± 0.03 mag fainter (21 plates). Using the comparison stars' rate (5 of 141 bins), two or more flagged bins out of 12 happens by chance 6.6% of the time. Without the ensemble zero-point, the same two bins remain flagged (0.24 ± 0.05 and 0.15 ± 0.04 mag). The hint does not hold up in the strict cut, which also drops plates that DASCH marks as poor quality. There, neither 1920s bin is flagged; 1940-1944 is flagged instead (0.14 ± 0.02 mag), and the chance level is 44%. The star's 1950-1954 bin is 0.17 ± 0.04 mag *brighter* than normal, so 5-yr offsets of this size occur in both directions. One comparison star has a 5-yr bin 0.31 mag faint. A 0.1-0.3 mag faint state in the 1920s, comparable to the 2021 depth, is therefore possible but not demonstrated.
- **DSS plates, 1979-1997.** We measured the star on every DSS plate that covers it, in an 8″ aperture calibrated on 32-38 Gaia DR3 stars within 1.5 mag of it, using synthetic photometry and a BP−RP colour term. The differences from normal (positive means fainter) are: SERC-I (1979 Jun 3, I) +0.03 ± 0.14, SERC-QV (1987 Apr 6, V) +0.08 ± 0.11, SERC-ER (1991 Apr 20, R) −0.08 ± 0.20, and AAO-R (1997 Mar 4, R) +0.05 ± 0.12 mag. A 6″ aperture agrees within 0.05 mag. Neither the STScI nor the ESO DSS server has the SERC-J blue plate for this field.

## Checks and limits

- **Blending.** Gaia DR3 lists a star with B = 12.76 30″ west of the target and a star with B = 10.43 60″ away. On Harvard's patrol cameras (plate scales 395-1446″/mm) these merge with the target. On the am series the target was detected on only 29 of 1,751 plates, while the comparison stars were detected on 106-634. We use only the narrow-field series (plate scale ≤ 210″/mm), for the target and the comparison stars alike. Stars within 15″ of the target add about 4% of its B flux, which barely dilutes a dip.
- **Deblending artefact.** We also drop points with DASCH blend flags. When they are kept (the loose cut), the 1-yr bins for 1926, 1929, 1931 and 1937 come out 0.2-0.6 mag faint. Of the 44 points that are more than 0.3 mag faint in that cut, 32 carry the SExtractor blend flag, and most are on the 10-inch Metcalf (mf) plates, where the 30″ neighbour is just resolved. Those dips are artefacts.
- **Missing detections.** The target is missing on 58 narrow-field plates that reach at least 0.5 mag below its median and on which at least 3 comparison stars are detected. For a comparison star the median is 5 such plates (range 2-33). The 58 plates are spread over 1896-1954. On 37 of them the limit is at least 1.5 mag fainter than the star. A 0.2 mag fade cannot explain these, so they are most likely catalog-matching failures caused by the neighbour, not dimming.
- **Sensitivity.** We added the 2021 ASAS-SN profile (half-year medians from 2021.0) to the star's DASCH points at 397 start dates from 1886.0 to 1985.0, 0.25 yr apart. The 1-yr rule recovers it 71 times (18%). Among the 33 start dates with at least 20 points in the event's first 2.5 years, it recovers 17 (52%). At half depth these fall to 9% and 24%. So the plates cannot rule out an event like the 2021 one in most of the century. DASCH has no usable narrow-field plates of this field from 1955 to 1978. The four DSS plates are single nights with 0.11-0.20 mag errors, so they could detect only a dip deeper than about 0.3 mag on those dates.
- **Passbands.** DASCH magnitudes are photographic B; the 2021 depth is from ASAS-SN g. The injection assumes the same depth in B.

## Data and reproduction

Run the scripts from `code/century-plates/` in this order: `asassn_lc.py`, `dasch_fetch.py` (about 15 minutes), `dasch_analysis.py`, `dss_plates.py`, `make_figure.py`. Each script's docstring gives its `uv run` line. The checks run as `DASCH_CUT=loose`, `DASCH_CUT=strict` or `DASCH_RAW=1 python dasch_analysis.py` and write `dasch_summary_loose.json`, `dasch_summary_strict.json` and `dasch_summary_raw.json`. The raw DASCH light curves (about 1 MB per star) and the DSS cutouts are downloaded again and not committed; the DSS images are licensed CC BY-NC-SA 4.0. [DASCH light-curve table (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/asassn-21js-blue-photometry/code/century-plates/dasch_lightcurve.csv) · [DSS plate photometry (CSV)](https://github.com/macrogrants/skydex/blob/main/findings/followups/asassn-21js-blue-photometry/code/century-plates/dss_plates.csv) · [DASCH summary (JSON)](https://github.com/macrogrants/skydex/blob/main/findings/followups/asassn-21js-blue-photometry/code/century-plates/dasch_summary.json)
