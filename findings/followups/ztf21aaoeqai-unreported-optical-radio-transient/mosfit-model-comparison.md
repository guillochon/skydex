---
parent: ztf21aaoeqai-unreported-optical-radio-transient
id: mosfit-model-comparison
title: "ZTF21aaoeqai: the 2021 flare fits several supernova models, and its radio source looks faster than the fitted ejecta"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-24"
summary: "MOSFiT fits put the 2021 flare at z < 0.25 if it was a supernova, but cannot tell nickel, magnetar and shock power apart. MOSFiT's tidal disruption model fits badly. The radio source needs three to four times the speed of the fitted ejecta."
evidence:
  - label: "Models that fit"
    value: "Best χ² for 121 points: nickel 128, magnetar 133, shock in a dense wind 125, shock in a dense shell 136"
  - label: "Model evidence"
    value: "Relative to nickel, ln Z is −1.7 to −3.3 for a magnetar, −1.9 to −5.3 for a wind and −5.3 to −5.9 for a shell"
  - label: "Tidal disruption"
    value: "χ² = 172 and ln Z lower by 22 with MOSFiT's standard limits; χ² = 155 and ln Z lower by 18 with much wider limits"
  - label: "Redshift"
    value: "95% ranges over the four models span 0.02–0.23 with a flat prior and 0.07–0.25 with a volume and host-luminosity prior"
  - label: "Radio speed"
    value: "Self-absorption in February 2026 needs an average speed 2.7–4.3 times that of the fitted ejecta, at any redshift the fits allow"
images:
  figure: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/assets/mosfit-model-comparison/model-fits.webp
  figure_caption: "Five MOSFiT models fitted to the same photometry. Lines and bands are the posterior median and 68% range; the quoted χ² is for the best fit, with a 5% model error. Bottom right: each filled point is one fit to the real flare. Open diamonds repeat the comparison on a simulated nickel supernova with the same dates and errors."
  figures:
    - src: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/assets/mosfit-model-comparison/redshift-and-speed.webp
      caption: "Left: redshift allowed by each model under two priors. Right: average speed of the radio source from 2021 to 2026, and of the optical photosphere up to 17 March 2021, for each assumed redshift. Both assume an explosion on 25 February 2021. The gray band is 10,000–30,000 km/s."
reproduce:
  command: "uv run --with numpy --with scipy --with astropy python findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/scripts/check.py"
  data_inputs: "The attached tables are enough to check the numbers here. Repeating the fits needs MOSFiT (github.com/guillochon/MOSFiT, commit ee50597) and dynesty."
  files:
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/README.md
      label: "Method, priors, controls and how to rerun"
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/scripts/check.py
      label: "Recomputes the main numbers without MOSFiT"
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/scripts/models.py
      label: "Models, priors and likelihood"
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/scripts/fit.py
      label: "One nested-sampling fit"
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/scripts/radio.py
      label: "Radio size, speed and energy"
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/data/phot.csv
      label: "ZTF, ATLAS and DECam photometry used in the fits"
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/out/summary.json
      label: "Every fit and control: evidence, χ² and parameters"
    - path: findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/code/mosfit-model-comparison/out/samples.csv
      label: "1,000 posterior samples per model"
---

## What this adds

[Joshua Wolk's follow-up](https://github.com/macrogrants/skydex/blob/main/findings/followups/ztf21aaoeqai-unreported-optical-radio-transient/radio-brightening-2026.md) showed that a supernova template matches the 2021 flare. Here I fit physical models to see which power sources the light curve allows, and what each one implies for the redshift and the radio source.

- **Not classified.** Radioactive nickel, a magnetar and shocks in dense gas all fit. The light curve does not choose between them.
- **Tidal disruption fits badly**, at least as MOSFiT models it.
- **If it was a supernova, it was nearby.** All four supernova models need z below about 0.25.
- **The radio source is too large for the fitted ejecta.** It needs a separate, faster outflow, or a radio spectrum that differs from the simple one assumed here.

## Photometry

I measured the flux again in 142 public ZTF difference images. The results agree with the 64 published detections (median difference 0.1σ). ATLAS fluxes are the nightly values from the earlier follow-up. My own reduction of the raw ATLAS measurements gives the same fits.

I also added two DECam images:

- **25 February 2021, i band:** 1.2 ± 2.1 µJy, so nothing was visible at about the time the flare began.
- **5 April 2021, u band:** 17 ± 12 µJy, too noisy to say much.

Every flux comes from images with the galaxy subtracted. This matters because the galaxy is only about 3 µJy, while a star 2.2″ away is about 130 µJy. Letting the ZTF zero levels float in the fits, in case some of that light was left behind, keeps the same models in contention and tidal disruption far behind.

## Which models fit

Each model has a free redshift, explosion date and host dust, plus an error term for the model itself. A higher ln Z means the data favor a model more, after allowing for its freedom.

| Model | Best χ² (121 points) | ln Z relative to nickel, each run | Independent check |
|---|---|---|---|
| Nickel-powered supernova | 128 | −0.4 to +0.6 (six runs) | — |
| Magnetar | 133 | −1.7, −3.3 | −3.1 |
| Shock in a dense wind | 125 | −5.3, −1.9, −4.9 | −4.9 |
| Shock in a dense shell | 136 | −5.9, −5.3 | −5.5 |
| Tidal disruption | 172 | −28.9, −27.4, −22.6 | −21.6 |

**The first four stay.** Nickel comes out slightly ahead, but the wind model's best fit is as good, and its lower ln Z partly reflects the priors. In a simulated nickel supernova with the same dates and errors, the magnetar and shell models scored slightly *higher* than nickel (+0.5 and +0.6). In a simulated shell explosion, the correct model led by only 2. Differences of a few units therefore mean little here.

**MOSFiT's tidal disruption model does not fit.** It stays too hot to match the flare's rapid reddening. A simulated tidal disruption sets the scale. There, the correct model reached the same best likelihood as nickel, although its ln Z was still 8 lower because of its priors. On the real flare its best likelihood is worse by 17 in ln L. Much wider limits improve the fit, but the best one found is still worse by 12, and it has a black hole at the lower limit of 10⁴ M☉. Other tidal disruption models could behave differently.

These results hold when I use only ZTF, drop the ZTF g band or cut the models' ultraviolet light. In the first two cases tidal disruption is still 11 to 12 below nickel.

## What each model implies

Values are medians with 68% ranges, for a flat redshift prior.

| Model | Redshift | Ejecta (M☉) | Ejecta speed (km/s) | Kinetic energy (10⁵¹ erg) | Host dust, A_V | Power source |
|---|---|---|---|---|---|---|
| Nickel | 0.08 (0.03–0.14) | 1.8 (0.6–4.1) | 17,000 (7,000–28,000) | 2.8 (0.2–18) | 0.1 | 0.6 (0.1–1.8) M☉ of nickel |
| Magnetar | 0.11 (0.07–0.17) | 1.5 (0.8–2.8) | 20,000 (12,000–33,000) | 3.4 (0.8–14) | 0.5 | Spin period 8 (5–14) ms, field 2 (1.3–3.5) × 10¹⁴ G |
| Wind | 0.12 (0.08–0.16) | 7.6 (0.8–11) | 22,000 (15,000–32,000) | 17 (3–42) | 0.8 | 0.09 (0.04–0.18) M☉ of gas |
| Shell | 0.12 (0.08–0.16) | 0.24 (0.14–0.51) | 26,000 (18,000–36,000) | 1.0 (0.4–2.4) | 0.6 | 0.08 (0.04–0.18) M☉ of gas |

**Redshift.** Weighting by volume and host luminosity moves the medians to 0.15–0.18. If the nickel model is limited to 0.6 M☉ of nickel and 2 × 10⁵² erg, the fit is just as good (χ² = 129) and z falls to 0.05, with a 95% range of 0.02–0.08. The host would then be a dwarf galaxy, with absolute r magnitude about −14 at z = 0.05.

**Colors alone also favor a low redshift.** A blackbody fit near peak gives an average photospheric speed of 11,000 km/s at z = 0.05, 24,000 km/s at z = 0.1 and 57,000 km/s at z = 0.2. [Type Ic supernovae with broad lines](https://doi.org/10.1051/0004-6361/201834429) typically reach around 20,000 km/s, so redshifts much above 0.1 need an unusual event. The survey photometric redshift of 0.38 (95% range 0.11–1.0) is higher, but light from the nearby star makes it unreliable.

**Even the ordinary case is unusual.** The limited nickel model has nickel in 11–41% of its ejecta. Averages for normal [Type Ic](https://doi.org/10.1051/0004-6361/202038890) and [broad-lined Ic](https://doi.org/10.1051/0004-6361/201834429) samples imply about 4–8%. This may mean that another power source contributed.

## The radio source

If self-absorption causes the falling flux below 1 GHz in February 2026, the peak flux and frequency give a size, assuming particles and magnetic field share the energy equally ([Chevalier 1998](https://doi.org/10.1086/305676)).

| Redshift | Radius (cm) | Average speed | Minimum energy (erg) | Luminosity (erg/s/Hz) |
|---|---|---|---|---|
| 0.05 | 5 × 10¹⁷ | 0.11c | 2 × 10⁵⁰ | 4 × 10²⁹ |
| 0.10 | 1 × 10¹⁸ | 0.22c | 1 × 10⁵¹ | 2 × 10³⁰ |
| 0.20 | 2 × 10¹⁸ | 0.44c | 6 × 10⁵¹ | 7 × 10³⁰ |

- **The ejecta are too slow.** In every supernova model the radio source must have moved 2.7–4.3 times faster than the outer edge of the fitted ejecta (68% ranges). The ratio hardly depends on redshift, because both speeds grow with distance in the same way. If free-free absorption dominates instead, this radius is a lower limit and the problem gets worse.
- **What could move that fast.** A small amount of very fast ejecta, a jet or a wind from a central engine could. The dense gas in the shock models cannot explain the radio emission directly, since the radio source is thousands of times farther out.
- **A magnetar would be stretched.** The fitted magnetars would still release about 4 × 10⁴⁰ erg/s in 2026. The 1.25 GHz emission alone equals about 8% of that. The spin-down power also falls with time, so the radio rise would need absorbing gas to clear.

The weak point is the peak frequency, 1.25 GHz. It comes from extrapolating a spectrum that ends at 1.07 GHz, and the smooth model is not a good statistical fit (χ² = 25 for 7 degrees of freedom). A true peak a few times higher in frequency would remove much of the speed problem. Scintillation adds further uncertainty.

## What I could not test

- **Active galaxy flares, off-axis jets and Type Ia supernovae** were not fitted. The earlier follow-up found that a dusty Type Ia fits about as well, and that an active nucleus and an off-axis jet remain possible.
- **Mixed power sources**, such as nickel plus a shock, were not fitted either.
- **X-rays:** I found no pointed observation of this position by Swift, Chandra, XMM-Newton, NuSTAR, NICER or ROSAT, and no source in the first eROSITA catalog.
- **Infrared:** NEOWISE shows no brightening, but the nearby star makes that a weak limit.
- **TESS** observed the field during the flare. I did not use those data.
- **The simulations** used one light curve per model, so they show the size of the effect and not its full scatter.

A spectrum of the galaxy would fix the redshift. A radio spectrum from 1 to 10 GHz would find the true peak and test the speed directly.

## Credits

This builds on the discovery by Josh Ludan and the radio and ATLAS measurements by Joshua Wolk. Data come from ZTF, ATLAS, DECam through the NOIRLab archive, the Legacy Surveys and ASKAP. Anthropic Claude ran the analysis and prepared the figures, code and text.
