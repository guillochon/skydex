---
parent: allsky-3-erosita-dark-tdes-gaia-dr4
id: host-subtracted-flares-tde-shock-fits
title: "Triad flares re-measured with host subtraction and fitted with MOSFiT tde_shock: 10^6.1-6.6 M☉ black holes in the faint, slow tail of TDEs"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-14
summary: "Independent host-subtracted Gaia DR4 and CFHT/DECam photometry confirms all three flares. MOSFiT tde_shock fits give log M_BH = 6.55, 6.1 and 6.4; the flares are fainter than ~80% of ZTF TDEs, and J161001's X-rays switched on 2.2-2.7 yr (rest) after its optical peak."
evidence:
  - label: Gaia host model
    value: "Scan-angle host model a0 + a1 cos2ψ + a2 sin2ψ fitted to 20-33 pre-flare transits per source; pre-flare residuals +0.05 ± 0.21, -0.06 ± 0.28, -0.16 ± 0.36 µJy (J161001, J064449, J145622)"
  - label: Gaia G peaks (host-subtracted)
    value: "J161001 35.9 µJy (MJD 57969); J064449 ≥ 50.6 µJy (first flare transit, MJD 58416); J145622 32.4 µJy (MJD 58673)"
  - label: CFHT/DECam differences
    value: "J161001 u 49.3 ± 1.6 / 48.4 ± 1.5 µJy, gri 30.4 ± 1.3 / 31.6 ± 2.6 µJy; J064449 g 27.2 ± 0.9 / 26.6 ± 0.9, r 27.1 ± 1.8 / 22.8 ± 1.6 µJy; J145622 g 17.0 ± 2.6 / 15.8 ± 2.3 µJy; every null pair consistent with 0"
  - label: J161001 late tail
    value: "+0.98 ± 0.33 µJy in 12 G transits 0.6-2.4 yr after the flare (3σ), falling from ~2 to ~0.5 µJy"
  - label: tde_shock black-hole masses
    value: "log M_BH = 6.55 (+0.10/-0.10), 6.11 (+0.53/-0.47, bimodal), 6.42 (+0.18/-0.17); host-galaxy estimates 6.7-8.1"
  - label: Population (ZTF, Yao+2023)
    value: "Peak log νL_ν(g) = 43.0, ≥43.1, 42.7 erg/s: 79-88% of the 33 ZTF TDEs are brighter. J064449 still at half its first-detection flux 105 rest-frame days later (longest ZTF t½ = 87 d)"
reproduce:
  command: "cd findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits && python3 scripts/13_population.py"
  files:
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/README.md
      label: Order of steps, external inputs (triad repo cutouts, MOSFiT tde-shock commit) and outputs
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/scripts/04_gaia_hostsub.py
      label: Gaia DR4 scan-angle host model and host-subtracted G/BP/RP fluxes with host-model systematics
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/scripts/06_image_diff.py
      label: PSF-matched CFHT/DECam difference photometry with catalogue zeropoints
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/scripts/07_mosfit_events.py
      label: Builds the MOSFiT event files
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/scripts/10_check_hostsub.py
      label: Host-subtraction checks
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/scripts/12_corner.py
      label: Weighted corner plots
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/scripts/13_population.py
      label: Comparison with Nicholl+2022 and Yao+2023
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/out/gaia_hostsub.ecsv
      label: Host-subtracted Gaia DR4 G/BP/RP photometry, all transits
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/out/image_diff_phot.ecsv
      label: CFHT/DECam difference photometry, every pair and aperture
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/out/mosfit_tde_shock_posteriors.json
      label: tde_shock posterior medians and 16th/84th percentiles
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/host-subtracted-flares-tde-shock-fits/out/population_context.json
      label: Peak luminosity, decline time, fitted and host black-hole masses for the three events
  data_inputs: "Gaia DR4 archive (epoch photometry, commanded scan law); CFHT/MegaCam and DECam cutouts from github.com/Belzedar94/allsky-3-erosita-dark-tdes-gaia-dr4 (635c153); SDSS DR18; Legacy Surveys DR10 Tractor; MOSFiT tde-shock branch (github.com/guillochon/MOSFiT, 6e409d3)"
images:
  figure: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/host-subtracted-flares-tde-shock-fits/population_context.webp
  figure_caption: "(a) tde_shock black-hole masses (symbols) against MOSFiT fits to 32 optical TDEs (grey, Nicholl+2022) and host-scaling masses of the ZTF sample (black, Yao+2023); bars and dotted lines are the host-galaxy estimates for our three hosts. (b) Star mass vs impact parameter. (c) Peak rest-frame g luminosity vs half-max decline time against the ZTF sample. (d) Optical-to-X-ray delays against three known delayed X-ray brightenings."
  figures:
    - src: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/host-subtracted-flares-tde-shock-fits/mosfit_tde_shock_fits.webp
      caption: "Host-subtracted photometry (Gaia G/BP/RP circles, CFHT squares, DECam diamonds; triangles are 3σ limits) with 80 posterior draws of the MOSFiT tde_shock model. Magenta: eROSITA X-ray peak."
    - src: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/host-subtracted-flares-tde-shock-fits/gaia_hostsub_lc.webp
      caption: "Host-subtracted Gaia DR4 light curves (AB µJy). Open circles are BP/RP transits that disagree with the same-transit G by more than 4σ + |G|; they are not fitted."
    - src: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/host-subtracted-flares-tde-shock-fits/gaia_raw_lc.webp
      caption: "Raw Gaia DR4 G fluxes with the fitted scan-angle host model, the flare window and the X-ray peak."
    - src: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/host-subtracted-flares-tde-shock-fits/corner_J161001.webp
      caption: "SRGE J161001.2+330121: weighted tde_shock posterior. β and T_visc are derived."
    - src: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/host-subtracted-flares-tde-shock-fits/corner_J064449.webp
      caption: "1eRASS J064449.4-603704: two black-hole-mass solutions (log M ≈ 5.6 and 6.6), because the optical peak fell in a Gaia gap."
    - src: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/host-subtracted-flares-tde-shock-fits/corner_J145622.webp
      caption: "eRASSU J145622.8-283853: two solutions that differ in impact parameter and host N_H; the high-N_H one is driven by two noisy RP detections."
---

## Summary

I re-measured the three flares from the archival data with my own host subtraction, fitted them with the `tde_shock` model of MOSFiT, and compared the results with published TDE samples. All three flares are recovered in both Gaia DR4 and the ground-based difference images. They come from 10^6.1–10^6.6 M☉ black holes, typical of optical TDEs, but the flares themselves are faint: 79–88% of the ZTF flux-limited sample is brighter at peak.

## 1. Host-subtracted photometry

**Gaia DR4.** Gaia's window samples a different part of an extended host on each scan, so the quiescent flux depends on scan angle ψ. For each source and band I fitted f(ψ) = a0 + a1 cos2ψ + a2 sin2ψ to the **pre-flare** transits only and subtracted it from every transit. The errors add the formal error, the extra scatter of the pre-flare residuals, the host-fit error and half the spread between constant, 2ψ and 1ψ+2ψ host models.

- The pre-flare residuals average +0.05 ± 0.21, −0.06 ± 0.28 and −0.16 ± 0.36 µJy, so the host model leaves no offset.
- The 2ψ term is empirical, not the host's shape. Two of the hosts are round (Legacy Surveys DR10 Tractor). For J161001 the modulation lines up with a G = 14.3 star 11.3″ away along Gaia's across-scan direction. Fitting the host to all quiescent transits instead of pre-flare only changes the flare fluxes by at most 0.85 µJy.
- **J161001 has a faint late tail:** +0.98 ± 0.33 µJy over 12 G transits 0.6–2.4 yr after the flare, falling from about 2 to 0.5 µJy. Including those transits in the host fit would bias the host high, which is why only pre-flare transits are used.

**CFHT/MegaCam and DECam difference imaging.** The cutouts are those of the triad repository. Each pair is PSF-matched with a Gaussian kernel and registered with an affine transform on common stars. The flux is measured in a 2×FWHM aperture at the nucleus, and the spread across apertures is added as a systematic. Zeropoints come from SDSS DR18 (north) or Gaia DR4 synthetic photometry (south), with a colour term.

| Event | Band, epoch (MJD) | Flare minus reference [µJy] | Null pair [µJy] |
|---|---|---|---|
| J161001 | CFHT u, 57959 (peak) | 49.3 ± 1.6, 48.4 ± 1.5 | 0.8 ± 1.2 |
| J161001 | CFHT gri, 57985 | 30.4 ± 1.3, 31.6 ± 2.6 | — |
| J161001 | CFHT r, 57924 (rise) | 13.4 ± 5.6, 18.6 ± 5.7 | −2.6 ± 10.9 |
| J064449 | DECam g, 58539 | 27.2 ± 0.9, 26.6 ± 0.9 | 0.4 ± 1.2 |
| J064449 | DECam r, 58539 | 27.1 ± 1.8, 22.8 ± 1.6 | — |
| J064449 | DECam g vs 2018-01-04 reference | 27.1 ± 7.1, 27.5 ± 8.3 | 0.5 ± 3.7, −0.4 ± 3.1 |
| J145622 | DECam g, 58640 (rise) | 17.0 ± 2.6, 15.8 ± 2.3 | 0.9 ± 2.5 (g), 5.3 ± 9.9 (i) |

The image fluxes agree with Gaia G at the same epochs: the ratio is 1.03 for J161001 gri and 0.87 for J161001 r. For J064449 it is 1.11 in g and 1.03 in r on the same night. These errors include the zeropoint and aperture systematics, so the detections are at S/N ≈ 6–30. That is lower than the significances on the parent page, but every flare stays clearly detected.

## 2. MOSFiT `tde_shock` fits

The model is the `tde_shock` branch of MOSFiT (commit 6e409d3): fallback accretion with a stream-shock luminosity term and a viscous delay. The fits use the Gaia G/BP/RP and image fluxes (dynesty, 300 live points, run to convergence). X-ray data are not fitted.

| Parameter | J161001 | J064449 | J145622 |
|---|---|---|---|
| log M_BH [M☉] | 6.55 (+0.10/−0.10) | 6.11 (+0.53/−0.47) | 6.42 (+0.18/−0.17) |
| M* [M☉] | 0.083 ± 0.008 | 0.07 (+0.08/−0.04) | 0.085 (+0.19/−0.01) |
| b | 0.98 (+0.07/−0.10) | 1.30 (+0.34/−0.32) | 0.38 (+0.99/−0.03) |
| efficiency | 0.0115, at the 0.01 floor | 0.034 | 0.0107, at the 0.01 floor |
| T_viscous [d] | 9.6 | 22 | 27 |

- **J161001** has a single, well-defined solution. With the earlier host subtraction, the fit sat at log M_BH = 5.4 with three parameters at their prior limits. Fitting the host to pre-flare transits only, and adding the host-model errors, moved it to this solution. Only the efficiency is now at a prior limit.
- **J064449** has two black-hole-mass modes, at log M ≈ 5.6 and 6.6. Gaia has no data for 255 days before the first flare transit, so the peak, and with it the mass, is not pinned down. The decline is well fitted.
- **J145622** has two solutions: b ≈ 0.36 with low host N_H, and b ≈ 1.4 with N_H ≈ 10^21.7. Two noisy RP detections push the model redder than the G and DECam g points allow. The black-hole mass is about the same in both.

## 3. Black-hole masses

| Event | tde_shock fit | Host M* (Reines & Volonteri 2015) | Host M–σ (σ from M*, Zahid+2016) |
|---|---|---|---|
| J161001 | 6.55 ± 0.10 | 6.7–6.9 | 7.0–7.9 |
| J064449 | 6.11 (+0.53/−0.47) | 6.7–7.0 | 7.0–8.1 |
| J145622 | 6.42 ± 0.18 | 6.9–7.1 | 7.7–8.1 |

All three fitted masses lie 0.2–0.6 dex below the host estimates from stellar mass, and further below M–σ. Light-curve masses scatter by 0.3–0.5 dex around host proxies ([Angus et al. 2026](https://arxiv.org/abs/2601.04406)), and fits without near-UV coverage tend to come out low. Only J161001 has UV data (CFHT u). For J161001 the fit is about 16× above the 2.2 × 10^5 M☉ that Sazonov et al. (2021) derived from the X-ray disk.

## 4. Context in the TDE population

The comparison samples are the 32 optical TDEs fitted with MOSFiT by [Nicholl et al. 2022](https://arxiv.org/abs/2201.02649) and the 33-event ZTF flux-limited sample of [Yao et al. 2023](https://arxiv.org/abs/2303.06523). Our peak luminosities convert the host-subtracted Gaia G peak to rest-frame g, assuming a 15,000–30,000 K blackbody (±0.03 dex).

- **Black-hole masses are typical.** The Nicholl sample has median log M_BH = 6.6 (16th–84th percentile 6.3–6.9), and the ZTF host-scaling masses have median 6.4 (5.6–7.2). J161001 and J145622 sit in the middle; J064449's low mode would be among the lowest.
- **The disrupted stars are at the low-mass end.** All three posteriors favour M* ≈ 0.07–0.09 M☉. Ten of the 32 Nicholl events (31%) also have M* ≤ 0.12 M☉, so this is common, and partly reflects the model's mass–luminosity degeneracy.
- **The flares are faint.** Peak log νL_ν(g) = 43.03 (J161001), ≥ 43.07 (J064449) and 42.70 (J145622) erg/s, against a ZTF median of 43.28. 79%, ≤ 79% and 88% of ZTF TDEs are brighter. The peaks are G ≈ 19.7–20.1 AB mag of nuclear light on top of the host, which helps explain why survey searches missed them; J161001's flare (2017) also predates ZTF.
- **J064449 fades slowly.** It is still at half its first-detection flux 105 rest-frame days later. The slowest ZTF TDE takes 87 days to fall to half its peak (median 29 d). Because the true peak was missed, this is not strictly a limit on t½, but such a slow decline is rare. J161001 (45 d) and J145622 (29 d) decline at typical rates.
- **The optical-to-X-ray delays are the longest known, but only J161001's is a real measurement.** Known delayed X-ray brightenings come 182 ± 5 d after optical onset in OGLE16aaa ([Kajava+2020](https://arxiv.org/abs/2006.11179)), about 200 d in AT2019azh ([Liu+2022](https://arxiv.org/abs/1912.06081)) and about 1 yr in ASASSN-15oi ([Gezari+2017](https://arxiv.org/abs/1712.03968)). Delayed X-ray peaks are also common among eROSITA-RU TDEs with optical flares ([Zhang+2025](https://arxiv.org/abs/2512.12480)).
  - **J161001** was X-ray faint in eRASS1 and bright in eRASS2, half a year later, so its X-ray turn-on is bracketed: 2.2–2.7 rest-frame years after the optical peak. That is 2–3 times the ASASSN-15oi delay. Panel (d) shows the eRASS2 end.
  - **J064449 and J145622** were already bright at their first eROSITA visit. For them, 558 and 404 days are separations between the optical peak and the first X-ray detection. The X-rays may have switched on at any time before that.
- **X-ray-selected TDEs often show weak optical flares.** [Grotova et al. 2025](https://arxiv.org/abs/2504.08424) found optical flares in 20% of eROSITA-DE TDEs. [Guolo et al. 2024](https://arxiv.org/abs/2308.13019) argued for a continuous range of optical-to-X-ray ratios across all TDEs, with optical and X-ray surveys picking out opposite ends. These faint, early optical flares in X-ray-selected events fit that picture.

## Caveats

- The `tde_shock` efficiency sits at its 0.01 lower bound for J161001 and J145622. The lower solutions may need a wider prior. A J161001 run with wider priors (efficiency 0.005–0.4, frad 0.005–1, lphoto 0–3) on the earlier photometry found this same high-mass solution with efficiency ≈ 0.007.
- The peak luminosities assume a blackbody and K-correct Gaia G to rest-frame g. They are accurate to about ±0.05 dex, not including that model assumption.
- The population numbers above come from the papers' own tables, transcribed from their arXiv LaTeX sources. The transcriptions are in `code/host-subtracted-flares-tde-shock-fits/data/literature/`.
