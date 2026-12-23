---
parent: wdj1926-0034
id: ps1-galex-ztf2026-phase-record
title: "WDJ1926-0034 over 16 years: the cycle keeps shortening, but it wanders, and the star looks cooler than thought"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-23"
summary: "Pan-STARRS (2010-13) and new ZTF images (2025.8-2026.6) extend the 298 s cycle to 16 years. It shortens by 6.6e-12 s/s on average and wanders by up to 0.17 cycle. GALEX sees the star; about 24,000 K fits best."
images:
  figure: findings/followups/wdj1926-0034/assets/ps1-galex-ztf2026-phase-record/figure.webp
  figure_caption: "Top left: time of maximum in each season, against the steady change fitted to ZTF 2018-2025 alone. Top right: the two data sets not used before, folded on the 16-year timing model. Bottom left: brightness by colour with simple blackbody curves. Bottom right: X-ray limits and starlight against the power two accretion models need."
evidence:
  - label: "Cycle change, 16 years"
    value: "Period changes by -6.63 +/- 0.13 e-12 s/s for one steady rate; seasons scatter by 0.074 cycle rms (22 s), at most 0.17"
  - label: "Changing rate preferred"
    value: "BIC better by 18 (12 to 18 when a survey is dropped or clock errors are added); second derivative 1.0e-10 cycles/d^3, half the earlier value"
  - label: "Controls"
    value: "Pan-STARRS amplitude 0.165 vs at most 0.073 in 131 field stars; ZTF 0.207 vs at most 0.012 in 265 field stars"
  - label: "GALEX NUV, 59.5 s"
    value: "30-38 counts, about 20.7 +/- 0.3 mag; at most 14.5 counts at 355 control positions"
  - label: "Temperature (blackbody)"
    value: "24,000 K, 90% range 19,000-36,000 K for E(B-V) = 0.25; 11,600 K with no dust"
  - label: "ROSAT all-sky limit"
    value: "Below 0.022 counts/s (90%), 0.1-2.4 keV"
reproduce:
  command: "cd findings/followups/wdj1926-0034/code/ps1-galex-ztf2026-phase-record && uv run --with numpy,pandas python check_phases.py"
  files:
    - path: findings/followups/wdj1926-0034/code/ps1-galex-ztf2026-phase-record/check_phases.py
      label: "Season phases, whole-cycle counts, steady against changing rate"
    - path: findings/followups/wdj1926-0034/code/ps1-galex-ztf2026-phase-record/ps1_epochs.csv
      label: "Pan-STARRS photometry of the star"
    - path: findings/followups/wdj1926-0034/code/ps1-galex-ztf2026-phase-record/ztf_forced_2024_2026.csv
      label: "ZTF photometry of the star, 2024-2026"
    - path: findings/followups/wdj1926-0034/code/ps1-galex-ztf2026-phase-record/phases.csv
      label: "Phase of maximum in each season"
  data_inputs: "Parent finding's ZTF and ATLAS tables; Gaia DR4 epoch photometry; Pan-STARRS single-epoch images (MAST); ZTF science images (IRSA); GALEX tile sg91; ROSAT all-sky survey"
---

## Findings

**The shortening is real. What drives it is still open.** This builds on the [first follow-up](https://skydex.org/wdj1926-0034#followup-gaia-ztf-atlas-12yr-timing-audit) and changes four of its conclusions.

### Measured

- **Longer record.** I measured the star again on Pan-STARRS and ZTF images, fitting its close neighbours at the same time. Both show the 298 s cycle. The 2026 maxima arrived 0.02 ± 0.05 cycle from the time predicted by ZTF 2018-2025 alone.
- **It wanders.** One steady rate follows all 16 years to within 0.17 cycle. A changing rate fits better, but neither predicts 2010-13 from later data. A steady rate plus an orbit of 12-16 years fits equally well.
- **Shape.** The peak is symmetric and sharper than the trough. Half-amplitudes are 0.23 in g and 0.19 in r, as fractions of the mean flux. Nothing repeats at 597 s (g: 0.006 ± 0.009).
- **Colour.** With the cycle removed, g − r is about −0.1. The catalogue value of −0.41 looks wrong because its r brightness is about 0.3 mag too faint, probably from crowding.

### What changes

- "At least 40,000 K" is not supported. The ultraviolet and optical light fit about 24,000 K, or less with less dust.
- The star is detected by GALEX. The catalogue blends it with a bright star 5″ away.
- The 11σ change in rate depended on adding Gaia. ZTF alone, or with ATLAS, does not need it.
- Not every pulsator is ruled out. Small hot subdwarf pulsators ([Kupfer et al. 2019](https://doi.org/10.3847/2041-8213/ab263c)) have periods of 200-475 s and similar temperatures. This star's amplitude is larger than theirs, and it would have to be about 8 kpc away.

### Inferred

- **Binary with a 298 s orbit.** Gravitational waves alone would shorten the period faster than the 16-year rate, even for the lightest pair of cold helium white dwarfs that fits. Mass transfer would have to slow it. LISA would then detect it: signal-to-noise 146-290 at 2 kpc in four years.
- **Binary with a 597 s orbit.** The stars' stretched shapes give at most about 0.10 half-amplitude. That is half of what is seen.
- **Spinning white dwarf fed by a companion.** The spin-up needs at least about 1e34 erg/s. ROSAT and the starlight allow that only beyond roughly 2.5-6 kpc, or if the power is hidden in the extreme ultraviolet.

My rough odds, a judgment and not a calculation: mass-transferring binary 45%, hot subdwarf pulsator 30%, fed spinning white dwarf 15%, something else 10%. A spectrum would decide: helium emission for the binary, subdwarf absorption lines for the pulsator.

### Limits

- I chose the image-quality cuts, error scaling and Pan-STARRS cycle counts after seeing the data. The next-best count is worse by 27 in BIC for a steady rate.
- GALEX covered less than a third of one cycle, so I added 0.2 mag of error.
- The distance is poorly known (Gaia parallax 0.54 ± 0.40 mas). I found no spectrum and no pointed X-ray observation. I could not check the NOIRLab archive or the XMM upper-limit server.
- Only `check_phases.py` runs from this folder. The other scripts are included as they were run and need downloaded images or tables that are not here.

Claude (Anthropic) did the analysis and drafted this text for James Guillochon.
