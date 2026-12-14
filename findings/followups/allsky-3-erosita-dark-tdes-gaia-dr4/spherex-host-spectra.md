---
parent: allsky-3-erosita-dark-tdes-gaia-dr4
id: spherex-host-spectra
title: "Triad TDE hosts: no pre-flare spectra exist; SPHEREx 0.75-5 µm shows quiescent starlight, no hot dust"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-14
summary: "All published optical host spectra (Keck 2021, WiFeS 2021, NTT 2023) were taken after the claimed flares and X-ray peaks. New SPHEREx 0.75-5 µm spectra of all three hosts show starlight, no hot-dust excess, and a flux constant to 1-2% over 2025-2026."
evidence:
  - label: Optical spectra (literature)
    value: "J161001: Keck-I/LRIS 2021-04-14 (Sazonov+2021). J064449: NTT/EFOSC2 2023-04-03, z=0.115. J145622: ANU 2.3m/WiFeS 2021-02-18, z=0.093 (eRO-ExTra, Grotova+2025). No pre-flare spectrum found"
  - label: SPHEREx data
    value: "1,622 IRSA L2 frames (spherex_dr1 + spherex_qr3), 2025-04-27 to 2026-11-01; 1,331 used after cuts"
  - label: Binned spectra
    value: "92-95 bins per host over 0.76-4.98 µm at R ~ 35-130; median S/N per bin 12 (J161001), 14 (J064449), 27 (J145622)"
  - label: Flux at 1.63-2.41 µm
    value: "461 ± 5 µJy (J161001), 560 ± 8 µJy (J064449), 2528 ± 19 µJy (J145622, two-source blend)"
  - label: Hot dust / AGN
    value: "Fν falls steadily from the rest-frame 1.6 µm stellar peak to 5 µm; CatWISE W1-W2 = 0.09 / 0.05 / 0.13 (Vega)"
  - label: Variability 2025-2026
    value: "Seasonal means within 2.3% of the average, all within 2σ (J145622 within 0.9%); DR1 and QR3 agree to 1%"
reproduce:
  command: "python3 findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/03_photometry.py"
  files:
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/README.md
      label: Order of steps, requirements, and column definitions
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/targets.py
      label: Host positions (Gaia DR3 or eRO-ExTra) and redshifts
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/01_framelist.py
      label: IRSA TAP query for every SPHEREx L2 frame covering each host
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/02_download.py
      label: IRSA cutout download (0.03 deg) with the per-exposure ePSF kept
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/03_photometry.py
      label: Per-frame PSF forced photometry of the host and its CatWISE neighbours
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/04_spectra.py
      label: Binning into spectra, CatWISE comparison, figure
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/05_variability.py
      label: Seasonal flux check and D3/D4 boundary step
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/spectrum_J161001.csv
      label: Binned SPHEREx spectrum, SRGE J161001.2+330121
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/spectrum_J064449.csv
      label: Binned SPHEREx spectrum, 1eRASS J064449.4-603704
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/spectrum_J145622.csv
      label: Binned SPHEREx spectrum, eRASSU J145622.8-283853
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/phot_J161001.csv
      label: Per-frame photometry, J161001
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/phot_J064449.csv
      label: Per-frame photometry, J064449
    - path: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/phot_J145622.csv
      label: Per-frame photometry, J145622
  data_inputs: "IRSA SPHEREx TAP and cutout service (spherex_dr1, spherex_qr3), IRSA CatWISE2020 TAP, Gaia DR3 TAP"
images:
  figure: findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/spherex-host-spectra/spherex_host_spectra.webp
  figure_caption: "SPHEREx 0.75-5 µm spectra of the three hosts. Grey points are single frames, blue points are bins at the SPHEREx resolution, and red squares are CatWISE2020 W1/W2. Dotted lines mark redshifted Paβ, the 1.6 µm stellar peak, Paα, the 3.3 µm PAH feature and Brα"
plot:
  mode: timeseries
  x_label: Rest-frame wavelength (µm)
  y_label: SPHEREx F_nu / mean F_nu at 1.63-2.41 µm observed
  series:
    - label: SRGE J161001 (z=0.131)
      style: points
      color: '#1d4ed8'
      points:
        - [0.6715, 0.3770]
        - [0.6885, 0.5096]
        - [0.7058, 0.4850]
        - [0.7236, 0.3518]
        - [0.7419, 0.5141]
        - [0.7606, 0.4271]
        - [0.7798, 0.5598]
        - [0.7995, 0.5273]
        - [0.8197, 0.5207]
        - [0.8404, 0.5701]
        - [0.8616, 0.5489]
        - [0.8833, 0.5579]
        - [0.9056, 0.6391]
        - [0.9285, 0.6153]
        - [0.9519, 0.6354]
        - [0.9845, 0.6777]
        - [1.0086, 0.6956]
        - [1.0333, 0.7558]
        - [1.0586, 0.7744]
        - [1.0846, 0.8437]
        - [1.1111, 0.8270]
        - [1.1383, 0.8687]
        - [1.1662, 0.8702]
        - [1.1948, 0.7168]
        - [1.2240, 0.8757]
        - [1.2540, 0.9461]
        - [1.2847, 0.9383]
        - [1.3162, 0.9371]
        - [1.3484, 1.0081]
        - [1.3814, 0.8439]
        - [1.4153, 1.0256]
        - [1.4591, 0.8858]
        - [1.4952, 0.9411]
        - [1.5321, 0.9737]
        - [1.5701, 0.9844]
        - [1.6089, 1.0536]
        - [1.6487, 1.0816]
        - [1.6895, 1.1159]
        - [1.7313, 1.0870]
        - [1.7741, 1.0511]
        - [1.8180, 1.0635]
        - [1.8630, 0.9453]
        - [1.9091, 1.0052]
        - [1.9563, 0.9156]
        - [2.0047, 0.9539]
        - [2.0543, 0.9226]
        - [2.1052, 0.9635]
        - [2.1706, 0.8045]
        - [2.2335, 0.8545]
        - [2.2981, 0.6651]
        - [2.3646, 0.6398]
        - [2.4330, 0.6325]
        - [2.5034, 0.5770]
        - [2.5759, 0.5557]
        - [2.6505, 0.6043]
        - [2.7272, 0.5720]
        - [2.8061, 0.5227]
        - [2.8873, 0.5910]
        - [2.9709, 0.5183]
        - [3.0568, 0.4626]
        - [3.1453, 0.4368]
        - [3.2363, 0.4935]
        - [3.3300, 0.5227]
        - [3.4016, 0.4424]
        - [3.4318, 0.4840]
        - [3.4621, 0.3565]
        - [3.4928, 0.4310]
        - [3.5237, 0.4891]
        - [3.5549, 0.4826]
        - [3.5864, 0.5445]
        - [3.6181, 0.5628]
        - [3.6501, 0.4584]
        - [3.6824, 0.4158]
        - [3.7150, 0.3832]
        - [3.7479, 0.3671]
        - [3.7811, 0.5425]
        - [3.8146, 0.4219]
        - [3.8483, 0.0383]
        - [3.8824, 0.5340]
        - [3.9235, 0.4781]
        - [3.9538, 0.3137]
        - [3.9844, 0.4020]
        - [4.0152, 0.2835]
        - [4.0463, 0.2144]
        - [4.0776, 0.3638]
        - [4.1091, 0.4083]
        - [4.1409, 0.3534]
        - [4.1730, 0.4045]
        - [4.2053, 0.4469]
        - [4.2378, 0.5201]
        - [4.2706, 0.3690]
        - [4.3036, 0.3862]
        - [4.3369, 0.4565]
        - [4.3704, 0.3619]
        - [4.4043, 0.3993]
    - label: 1eRASS J064449 (z=0.115)
      style: points
      color: '#d97706'
      points:
        - [0.6811, 0.4261]
        - [0.6983, 0.4177]
        - [0.7159, 0.4007]
        - [0.7340, 0.5086]
        - [0.7525, 0.4628]
        - [0.7715, 0.4515]
        - [0.7909, 0.4613]
        - [0.8109, 0.4771]
        - [0.8314, 0.6091]
        - [0.8523, 0.5376]
        - [0.8739, 0.5480]
        - [0.8959, 0.6987]
        - [0.9185, 0.6101]
        - [0.9417, 0.7048]
        - [0.9655, 0.6752]
        - [0.9986, 0.8098]
        - [1.0230, 0.8066]
        - [1.0481, 0.8433]
        - [1.0737, 0.7862]
        - [1.1000, 0.8275]
        - [1.1270, 0.8612]
        - [1.1546, 0.8958]
        - [1.1828, 0.8678]
        - [1.2118, 0.9159]
        - [1.2415, 0.9698]
        - [1.2719, 1.0233]
        - [1.3030, 0.9620]
        - [1.3349, 1.0030]
        - [1.3676, 0.9846]
        - [1.4011, 0.9855]
        - [1.4354, 0.9650]
        - [1.4799, 0.9669]
        - [1.5165, 1.0835]
        - [1.5540, 1.1518]
        - [1.5924, 1.1504]
        - [1.6722, 1.1824]
        - [1.7994, 0.9476]
        - [1.8439, 1.0459]
        - [1.8896, 0.9887]
        - [1.9363, 1.0195]
        - [1.9842, 0.9590]
        - [2.0333, 0.9751]
        - [2.0836, 0.9422]
        - [2.1352, 0.8959]
        - [2.2016, 0.8826]
        - [2.2653, 0.8024]
        - [2.3309, 0.6864]
        - [2.3983, 0.6390]
        - [2.4677, 0.5929]
        - [2.5391, 0.5941]
        - [2.6126, 0.5566]
        - [2.6882, 0.5661]
        - [2.7660, 0.4774]
        - [2.8461, 0.4808]
        - [2.9285, 0.4981]
        - [3.0132, 0.4748]
        - [3.1004, 0.4801]
        - [3.1902, 0.4644]
        - [3.2825, 0.4406]
        - [3.3775, 0.4379]
        - [3.4501, 0.4806]
        - [3.4807, 0.4001]
        - [3.5115, 0.5678]
        - [3.5426, 0.4495]
        - [3.5739, 0.4426]
        - [3.6056, 0.5072]
        - [3.6375, 0.4740]
        - [3.6697, 0.5070]
        - [3.7022, 0.4060]
        - [3.7350, 0.4089]
        - [3.7680, 0.4046]
        - [3.8014, 0.4586]
        - [3.8350, 0.4116]
        - [3.8690, 0.4185]
        - [3.9032, 0.3782]
        - [3.9378, 0.4049]
        - [3.9794, 0.3526]
        - [4.0102, 0.3560]
        - [4.0412, 0.3139]
        - [4.0725, 0.3079]
        - [4.1040, 0.3326]
        - [4.1358, 0.4378]
        - [4.1677, 0.2379]
        - [4.2000, 0.1482]
        - [4.2325, 0.2624]
        - [4.2652, 0.3035]
        - [4.2982, 0.4127]
        - [4.3315, 0.3419]
        - [4.3650, 0.1879]
        - [4.3987, 0.3501]
        - [4.4328, 0.0285]
        - [4.4671, 0.0949]
    - label: eRASSU J145622 (z=0.093)
      style: points
      color: '#059669'
      points:
        - [0.6948, 0.3574]
        - [0.7123, 0.3560]
        - [0.7303, 0.4564]
        - [0.7487, 0.4349]
        - [0.7676, 0.4596]
        - [0.7870, 0.4814]
        - [0.8069, 0.5152]
        - [0.8272, 0.4711]
        - [0.8481, 0.4541]
        - [0.8695, 0.5291]
        - [0.8914, 0.5920]
        - [0.9139, 0.6675]
        - [0.9370, 0.6131]
        - [0.9607, 0.6441]
        - [0.9849, 0.6950]
        - [1.0187, 0.7329]
        - [1.0436, 0.7400]
        - [1.0692, 0.7531]
        - [1.0953, 0.7439]
        - [1.1222, 0.7229]
        - [1.1496, 0.7254]
        - [1.1778, 0.7892]
        - [1.2066, 0.8490]
        - [1.2362, 0.8989]
        - [1.2665, 0.8328]
        - [1.2975, 0.9380]
        - [1.3293, 0.9590]
        - [1.3618, 0.9402]
        - [1.3952, 0.8944]
        - [1.4293, 0.9798]
        - [1.4643, 1.0012]
        - [1.5096, 0.9296]
        - [1.5470, 1.0396]
        - [1.5853, 0.9621]
        - [1.6245, 0.9501]
        - [1.6647, 1.2799]
        - [1.7059, 1.1896]
        - [1.7481, 1.1749]
        - [1.7913, 1.0980]
        - [1.8356, 1.0059]
        - [1.8811, 1.0182]
        - [1.9276, 0.9896]
        - [1.9753, 0.9320]
        - [2.0242, 0.9826]
        - [2.0742, 0.9437]
        - [2.1256, 0.8485]
        - [2.1782, 0.8960]
        - [2.2459, 0.8563]
        - [2.3109, 0.8550]
        - [2.3778, 0.6221]
        - [2.4466, 0.6069]
        - [2.5174, 0.5837]
        - [2.5903, 0.5840]
        - [2.6652, 0.5893]
        - [2.7424, 0.5470]
        - [2.8217, 0.5471]
        - [2.9034, 0.5664]
        - [2.9874, 0.5274]
        - [3.0739, 0.4742]
        - [3.1628, 0.5327]
        - [3.2544, 0.5121]
        - [3.3486, 0.5591]
        - [3.4455, 0.4802]
        - [3.5196, 0.4961]
        - [3.5507, 0.4769]
        - [3.5822, 0.4873]
        - [3.6139, 0.4763]
        - [3.6459, 0.4355]
        - [3.6782, 0.4496]
        - [3.7107, 0.4183]
        - [3.7436, 0.4510]
        - [3.7767, 0.4836]
        - [3.8101, 0.3997]
        - [3.8439, 0.4680]
        - [3.8779, 0.3453]
        - [3.9122, 0.4211]
        - [3.9468, 0.4103]
        - [3.9818, 0.3389]
        - [4.0170, 0.4031]
        - [4.0595, 0.4466]
        - [4.0909, 0.3528]
        - [4.1545, 0.4044]
        - [4.1866, 0.3164]
        - [4.2190, 0.2912]
        - [4.2516, 0.3565]
        - [4.2845, 0.4043]
        - [4.3177, 0.2572]
        - [4.3511, 0.2856]
        - [4.3847, 0.3448]
        - [4.4186, 0.2667]
        - [4.4528, 0.2664]
        - [4.4873, 0.2946]
        - [4.5220, 0.3125]
        - [4.5570, 0.2467]
---

## Findings

**Question.** Is there a spectrum of any of the three hosts from before or after the claimed optical flares? And what does SPHEREx, the new all-sky 0.75-5 µm survey, show for these hosts?

### 1. Published optical spectra: none from before the flare

Each host has exactly one published optical spectrum. Each was taken after both the claimed Gaia flare and the eROSITA X-ray peak, and long after the flare had faded.

| Host | Spectrum | Date | Claimed optical flare | X-ray detection |
|---|---|---|---|---|
| SRGE J161001.2+330121 | Keck-I/LRIS, 300 s ([Sazonov et al. 2021](https://arxiv.org/abs/2108.02449), Table 7) | 2021-04-14 | Jun-Dec 2017 | eRASS2, 2020 Aug 14-16 |
| 1eRASS J064449.4-603704 | NTT/EFOSC2 ([eRO-ExTra, Grotova et al. 2025](https://arxiv.org/abs/2501.04208), Table 3) | 2023-04-03 | peak ≤ MJD 58416 (2018 Oct) | peak MJD 58974 (2020 May) |
| eRASSU J145622.8-283853 | ANU 2.3m/WiFeS (eRO-ExTra, Table 3) | 2021-02-18 | 2019 Jun | peak MJD 59076 (2020 Aug) |

- **J161001.** The Keck spectrum shows narrow Hα, Hβ, [N II], [S II] and [O II] (Sazonov et al. Table 9), with z = 0.1309 and EW(Hα) = 6.7 Å. The table gives no [O III] flux, no broad lines and no BPT class.
- **Redshift refinements.** eRO-ExTra gives z = 0.115 for J064449, where the parent quotes 0.12, and z = 0.093 for J145622, where the parent quotes 0.09. These change the rest-frame delays only slightly: ≥ 500 d for J064449 and 370 d for J145622, against the parent's ≥ 498 d and 371 d.
- **Pre-flare search.** SDSS DR18 has no spectrum within about 1′ of J161001. The other two hosts are outside the SDSS footprint. Neither Sazonov et al. nor eRO-ExTra lists an archival spectrum for these hosts. DESI DR1 (NOIRLab Data Lab) and 6dFGS (VizieR) could not be queried on 2026-12-14 because both services were down, so those two archives remain unchecked. DESI matters only for J161001 (Dec +33). The southern hosts have G ≈ 21, which is fainter than the 6dFGS limit.

The flare epochs therefore have no spectroscopic coverage, and every existing spectrum shows the host 1.7-4.5 yr after its flare.

### 2. SPHEREx 0.75-5 µm spectra of all three hosts

SPHEREx observed every host repeatedly, which gives a near-IR spectrum of each host.

**Data.** IRSA has 431, 834 and 357 SPHEREx Level-2 frames that cover J161001, J064449 and J145622. These are in `spherex_dr1` (268, 617 and 247 frames) and `spherex_qr3` (163, 217 and 110). They span 2025-04-27 to 2026-11-01, which is 4.9-6.2 yr after the X-ray peaks.

**Method.** For each frame:
- **Cutout:** download a 0.03° cutout (about 17 pixels of 6.2″) from IRSA.
- **PSF fit:** fit the host at a fixed position with the effective PSF (ePSF) stored with that exposure, which is oversampled ×5.
  - The CatWISE2020 neighbours with W1 < 17.5 are fitted at the same time, plus a plane for the background.
  - The fit is weighted by the pipeline variance, and flagged pixels are left out.
- **Wavelength:** read the wavelength and bandwidth at the host's detector position from the frame's spectral WCS (`WCS-WAVE`) table.

The frames are then combined into bins whose width follows the SPHEREx resolution (R = 35-41 below 3.82 µm, 112-128 above), using a 3σ-clipped weighted mean. Errors are inflated by √χ²ᵣ.

**Results.**
- **Constant with time.** Within each host, the fluxes from the two releases, the six detectors and the seasons all agree.
- **Matches WISE in W1.** The SPHEREx flux near 3.4 µm agrees with CatWISE2020 W1 to within 5-10%.

| Host | Frames used | Bins | Median S/N per bin | 0.75-1.10 µm | 1.10-1.62 µm | 1.63-2.41 µm | 2.42-3.82 µm | 3.83-5.00 µm | CatWISE W1 / W2 |
|---|---|---|---|---|---|---|---|---|---|
| J161001 | 411 | 95 | 12 | 243 ± 5 | 385 ± 6 | 461 ± 5 | 261 ± 4 | 192 ± 7 | 224 / 135 µJy |
| J064449 | 576 | 92 | 14 | 274 ± 5 | 511 ± 6 | 560 ± 8 | 312 ± 5 | 224 ± 6 | 303 / 176 µJy |
| J145622 | 344 | 94 | 27 | 1281 ± 11 | 2088 ± 17 | 2528 ± 19 | 1425 ± 9 | 1019 ± 13 | 1386 / 869 µJy |

Fluxes are in µJy.

![SPHEREx host spectra](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/assets/spherex-host-spectra/spherex_host_spectra.webp)

- **Starlight, with no hot dust.** All three spectra peak at the 1.6 µm stellar H⁻ feature, which appears at the expected observed wavelength for each redshift (1.75-1.81 µm). From there, Fν falls steadily to 5 µm. None of the three shows the rise at 2-5 µm in the rest frame that hot dust around an active nucleus would produce. CatWISE gives W1-W2 = 0.09, 0.05 and 0.13 mag (Vega), far below the usual 0.8 mag AGN cut.
  - This supports the parent's description of these galaxies as having no luminous AGN in the near-IR.
  - The narrow lines in the J161001 Keck spectrum still allow weak nuclear activity, such as a LINER. SPHEREx cannot test for that.
- **No emission lines.** At R ≈ 40 and this S/N, no Paα, Paβ, Brα or 3.3 µm PAH emission is detected. No line excess stands above the bin errors.
- **No late-time variability (2025-2026).** Each frame was divided by the binned spectrum at its wavelength, and the ratios were averaged per survey season.
  - J161001: 1.002 ± 0.011, 1.023 ± 0.012 and 0.993 ± 0.010 over 3 seasons.
  - J064449: 0.983-1.015, with errors of 0.013-0.026, over 7 seasons.
  - J145622: 1.002 ± 0.004, 0.991 ± 0.005 and 1.006 ± 0.005 over 3 seasons.

  No season differs from the mean by more than 2σ. Any near-IR echo or rebrightening 5-6 yr after these flares is therefore below about 2% of the host light (below 1% for J145622).

## Caveats

- **Detector-boundary step.** All three spectra drop by a factor of 0.82-0.87 at 2.42 µm, the boundary between detectors D3 and D4. The step falls at the same observed wavelength for all three redshifts, so it is instrumental (calibration, or PSF-fit flux loss for slightly extended galaxies). It is not a real feature such as the 2.3 µm CO absorption. It is not corrected here, so compare colours within a single detector.
- **Point-source fit.** The galaxies at z ≈ 0.1 are slightly extended compared with the 6.2″ pixels and the ~9″ PSF FWHM. The PSF-fit fluxes therefore probably miss 5-15% of the total host light. Separately, CatWISE W2 is 15-40% below the SPHEREx flux at 4.6 µm, most of all for J161001 (the faintest host). The cause of that difference has not been established.
- **Blends.**
  - J145622 is measured as the blend of two CatWISE sources 4″ apart (W1 = 14.0 and 14.2). SPHEREx cannot separate them.
  - J064449 includes a W1 = 17.1 source 2.8″ from the host.
  - J161001 has a W1 = 12.7 source 11″ away. It is fitted simultaneously, but any mismatch in the PSF wings could leak some of its light into the host flux.
- **Calibration versions.** The data mix `spherex_dr1` with the newer quick-release data (`spherex_qr3`), which is less finely calibrated. They agree to within 1% for these hosts.
- **What this cannot test.** These observations come 5-6 yr after the X-ray peaks and are consistent with a quiescent host. They can neither confirm nor rule out the 2017-2019 optical flares claimed in the parent.

## Data and reproduction

The scripts are in `code/spherex-host-spectra/`; [README](https://github.com/macrogrants/skydex/blob/main/findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/README.md) gives the order to run them in. Run `01_framelist.py` to `05_variability.py` in order. The cutouts (about 260 MB) are downloaded again and not committed. Steps 3-5 reproduce the committed CSVs byte for byte.

Binned spectra (CSV): [J161001](https://github.com/macrogrants/skydex/blob/main/findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/spectrum_J161001.csv) · [J064449](https://github.com/macrogrants/skydex/blob/main/findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/spectrum_J064449.csv) · [J145622](https://github.com/macrogrants/skydex/blob/main/findings/followups/allsky-3-erosita-dark-tdes-gaia-dr4/code/spherex-host-spectra/spectrum_J145622.csv)

SPHEREx data are from the NASA/IPAC Infrared Science Archive (SPHEREx DR1 and Quick Release).
