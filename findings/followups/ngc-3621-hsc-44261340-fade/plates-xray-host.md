---
parent: ngc-3621-hsc-44261340-fade
id: plates-xray-host
title: "No outburst on photographic plates from 1889 to 1992, no X-rays at the position, and no Hubble data inside the 2004–2013 window"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-18"
summary: "DSS plate differences show no outburst to M ≈ −9.7 in 1957–1992. Swift XRT gives L_X < 1.7 × 10³⁸ erg/s in 2011–2012 and Chandra < 1.3 × 10³⁷ erg/s in 2026. The 2008 Chandra subarray misses the star. Hubble has no image inside the window and no spectrum."
evidence:
  - label: "DSS plate differences"
    value: "POSS-I O 1957 − SERC-J 1978 (B) and POSS-I E 1957 − AAO-SES 1992 (R): residuals −1.8σ and −0.9σ. 3σ limits B > 19.8 and R > 19.6, or M_B > −9.6 and M_R > −9.7 on each date"
  - label: "Harvard plates (DASCH)"
    value: "1,901 calibrated exposures from 1889 to 1989. The median local limit is B = 13.4 and the deepest 17.65 (M_B ≈ −11.8). Only 51 years have a plate deeper than B = 15"
  - label: "X-rays inside the window"
    value: "Swift XRT 2011–2012, 11 observations, 30.3 ks: 3 counts in 10″, 1.1 expected. L_X(0.5–7 keV) < 1.7 × 10³⁸ erg/s (3σ). Chandra ObsID 9278 (2008) used a 128-row subarray that misses the star"
  - label: "X-rays after the fade"
    value: "Chandra ACIS-S, 0 counts at the position in 2024-04-21, 2024-04-26 and 2026-06-05 (0.03–0.27 background). L_X < 3.7, 3.8 and 1.3 × 10³⁷ erg/s (3σ)"
  - label: "Archive coverage"
    value: "Hubble: no image of the star between 2003-02-03 and 2019-12-13, and no spectrum (all 13 spectra within 3′ are of SN 2024ggi). The 2019 PHANGS-HST ACS parallels lie 4.3′ and 6.7′ away and miss it. Roman: no MAST observations within 30′"
images:
  figure: findings/followups/ngc-3621-hsc-44261340-fade/assets/plates-xray-host/figure.png
  figure_caption: "Left: DSS same-band plate differences, 1957 minus 1978 (B) and 1957 minus 1992 (R), at ±4σ. Right: Chandra ACIS-S 0.5–7 keV events in 2024 and 2026. Each panel is 60″, north up, east left. Blue ticks mark the star. No panel shows a source at the position."
reproduce:
  command: "python3 findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/make_figure.py"
  data_inputs: "STScI and ESO DSS cutout servers (DSS images CC BY-NC-SA 4.0, not committed), Gaia DR3 TAP, DASCH DR7 through daschlab 1.1, CXC archive level-2 event files, HEASARC TAP and the Swift archive, MAST, VizieR (z0MGS, PHANGS-ALMA), the Open Supernova Catalog (github.com/astrocatalogs/supernovae, output/catalog.json)."
  files:
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/dss_limits.py
      label: "Single-plate DSS limits, calibrated on Gaia DR3"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/dss_diff.py
      label: "Same-band DSS plate differences"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/dasch_coverage.py
      label: "DASCH plate coverage and limiting magnitudes"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/xray_search.py
      label: "HEASARC observation logs and X-ray catalogues"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/chandra_coverage.py
      label: "Whether the star lies on exposed ACIS pixels"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/chandra_limits.py
      label: "Chandra counts and upper limits"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/swift_xrt.py
      label: "Stacked Swift XRT counts and limits"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/hst_visit_coverage.py
      label: "Hubble single-visit coverage, spectra and Roman holdings"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/osc_search.py
      label: "Open Supernova Catalog search"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/sn_swift_check.py
      label: "Swift coverage by year"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/host_sfr.py
      label: "Host star formation rate and stellar mass"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/make_figure.py
      label: "Figure"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/dss_limits.csv
      label: "DSS single-plate limits"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/dss_diff.json
      label: "DSS plate-difference limits"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/chandra_limits.json
      label: "Chandra counts and limits"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/swift_xrt.json
      label: "Swift XRT stacks and limits"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/plates-xray-host/hst_visit_coverage.json
      label: "Hubble coverage and spectra"
---

## What this adds

The [parent entry](https://skydex.org/ngc-3621-hsc-44261340-fade) and the four follow-ups by Joshua Wolk cover the Hubble, VLT, NTT, Spitzer and JWST data from 1999 onward. This note checks the older plates, the X-ray archives, supernova catalogues and archive coverage. It also adds the host galaxy's star formation rate. Throughout we use μ = 29.11, Galactic E(B−V) = 0.071 (A_B 0.29, A_R 0.18, A_I 0.13), and no extinction inside NGC 3621.

## Photographic plates: no earlier giant outburst

Before it faded the star was I ≈ 22.7 (M_I ≈ −6.5), far below any plate limit. The plates can only rule out a large outburst at this position, such as a supernova impostor or a luminous red nova, before about 1992.

- **DSS, single plates.** Five plates cover the star: POSS-I O and E (1957-04-30), SERC-J (1978-03-10), SERC-I (1989-01-29) and AAO-SES R (1992-04-25). We measured 3″ apertures with a 6–9″ local sky. Each plate is calibrated on 160–180 Gaia DR3 stars. The noise comes from 400 random apertures on the disk 45–110″ from the nucleus; the star is 73″ out. The star's excess lies between −1.0σ and +0.3σ on every plate. The 3σ limits are 18.1–19.7 mag (M = −9.7 to −11.3). The disk's H II regions and clusters set these limits: its scatter is 2.4–15 times the empty-sky scatter, and away from the galaxy the plates reach 20.1–23.8.
- **DSS, same-band differences.** Subtracting a later plate in the same band removes the steady disk light. We matched the stellar FWHM (about 4.8″) and fitted a linear scale over a 4′ box. The residual at the star is −1.8σ for 1957 − 1978 (B) and −0.9σ for 1957 − 1992 (R). The 3σ limits are B > 19.8 and R > 19.6, or **M_B > −9.6 and M_R > −9.7**, on each of the four dates. This rules out an event as bright as a supernova or most supernova impostors (M ≈ −11 to −14) on those dates. It does not rule out a faint luminous red nova.
- **Harvard plates (DASCH).** 1,901 exposures with photometric solutions cover the position from 1889 to 1989. Their median local limit is B = 13.4, the 90th percentile 16.7, and the deepest 17.65 (mf series, 1935 and 1942). Only 51 calendar years have a plate deeper than B = 15. The nominal limits are M_B < −16.0 (median) to −11.8 (deepest). The star sits inside the galaxy's light at Harvard plate resolution, so the real limits are brighter. DASCH rules out only a supernova-bright event, and only on the dates of deep plates.

## X-rays: nothing at the position, before or after

- **Chandra 2008 does not cover the star.** ObsID 9278 (2008-03-06, 21 ks) falls inside the 2004.4–2013.0 window. It used a 128-row subarray (chip rows 449–576), and the star lies at chip row ≈ 604. The zero counts at the position therefore say nothing.
- **Swift XRT 2011–2012 (inside the window).** We stacked 11 observations totalling 30.3 ks. There are 3 counts within 10″ of the star, against 1.1 expected from a background annulus on the side away from the nucleus (p = 0.10). The 3σ limit is **L_X(0.5–7 keV) < 1.7 × 10³⁸ erg s⁻¹**, assuming Γ = 1.7 and Galactic N_H, with an approximate count-to-flux factor.
- **Chandra 2024–2026 (after the fade).** ACIS-S detects 0 counts (0.5–7 keV) in a 90% PSF circle at the star on 2024-04-21, 2024-04-26 and 2026-06-05, against 0.07, 0.07 and 0.27 background counts expected. The 3σ limits are **L_X < 3.7, 3.8 and 1.3 × 10³⁷ erg s⁻¹**.
- **Swift XRT 2017–2025.** 129 observations (275 ks) give 28 counts in 10″ against 14.5 expected. The 10″ circle includes 5XMM J111813.7−324935, 12.7″ from the star, and unresolved disk emission. Chandra finds nothing at the star itself, so this excess does not belong to it.
- **Catalogues.** There is no source within 30″ in the Chandra Source Catalog 2.1, the ROSAT 2RXS catalogue or the ULX catalogue. The nearest XMM source is 5XMM J111813.7−324935, 12.7″ away with a 2.0″ error radius. This is closer than the 4XMM source about 50″ away named in the earlier follow-up, but it is still not the star.

These limits rule out a bright accreting source during the window and since. A quiet collapse to a black hole is not expected to emit X-rays.

## Supernova catalogues

The Open Supernova Catalog has 72,145 entries with discoveries to 2020-12-05. None lies within 10′ of the position, and none lists NGC 3621 as host. The catalogue ends before SN 2024ggi. A query of the Asiago catalogue through VizieR failed with HTTP 404. For 2016 onward, the parent's TNS screen found only SN 2024ggi, 120.6″ away. No supernova or impostor has been recorded at this position.

## Archive coverage

- **Hubble imaging of the star.** In date order: WFPC2 F658N (2001-04-27); ACS F435W, F555W and F814W (2003-02-03); WFC3 F275W and F336W (2019-12-13); WFC3 F300X (2023-05-17); ACS F475W, F606W and F814W (2023-12-28); and WFC3 F657N (2025-01-25). **Hubble has no image of the star inside the 2004.4–2013.0 window.** The 2019 PHANGS-HST ACS F606W and F814W visits are parallels centred 4.3′ and 6.7′ away and miss the star. MAST's multi-visit skycell products list a 2019 F606W date at this position, but the F606W pixels on the star come from 2023.
- **Hubble spectra.** None of the star. All 13 spectra within 3′ (STIS G140L and G230L) are of SN 2024ggi, and there are no slitless observations.
- **Roman.** MAST holds no Roman observations within 30′ as of 2026-12-18. Roman is still commissioning; NASA's first images released on 2026-12-07 cover other fields. NGC 3621 is not in Roman's core surveys, so data here would need a dedicated observation.

## Host galaxy

NGC 3621 is a bulgeless SA(s)d spiral on the star-forming main sequence. Its star formation rate is 0.83 M☉ yr⁻¹ (z0MGS, log SFR = −0.08 ± 0.2, FUV + WISE4; 0.09 dex above the main sequence) or 1.0 M☉ yr⁻¹ (PHANGS-ALMA). Its stellar mass is log M* = 9.91–10.06 and its H I mass log M_HI = 9.66. These rates imply about 0.006–0.010 core-collapse supernovae per year, one per 100–170 years, plus about 0.001 Type Ia per year. With the PHANGS inclination (65.8°) and position angle (343.8°), the star lies about 150″ from the centre after deprojection: 4.9 kpc at 6.64 Mpc, or about half of r₂₅. Blue supergiants beyond 7 kpc give a metallicity of −0.30 dex ([Kudritzki et al. 2014](https://doi.org/10.1088/0004-637x/788/1/56)). There is no stellar measurement at the star's radius. The nucleus hosts a weak AGN ([Satyapal et al. 2007](https://doi.org/10.1086/519995); [Gliozzi et al. 2009](https://doi.org/10.1088/0004-637x/700/2/1759)).

## Limits of these checks

The DSS plates sample four dates and DASCH about 51 deep years. An outburst lasting weeks to months could fall between them. Every plate limit lies far above the star's normal brightness. Extinction inside NGC 3621 would make each absolute-magnitude limit brighter. The X-ray count-to-flux factors are approximate, so the luminosity limits carry roughly 30% systematic uncertainty.

## Data and analysis

The data come from the Digitized Sky Survey (STScI and ESO), DASCH (Harvard College Observatory), the Chandra X-ray Center, Swift (HEASARC), MAST and Gaia DR3. Run the scripts in `code/plates-xray-host/` in this order: `dss_limits.py`, `dss_diff.py`, `dasch_coverage.py`, `xray_search.py`, `chandra_coverage.py`, `chandra_limits.py`, `swift_xrt.py`, `sn_swift_check.py`, `osc_search.py`, `hst_visit_coverage.py`, `host_sfr.py` and `make_figure.py`. Each docstring gives its `uv run` line. The DSS images, the DASCH session, the Chandra and Swift event files and the Open Supernova Catalog file are downloaded again and not committed. The JSON and CSV outputs are committed.

Anthropic Claude ran the archive searches and measurements and drafted this note. James Guillochon takes responsibility for it.
