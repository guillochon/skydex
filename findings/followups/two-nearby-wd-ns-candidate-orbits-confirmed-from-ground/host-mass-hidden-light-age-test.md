---
parent: two-nearby-wd-ns-candidate-orbits-confirmed-from-ground
id: host-mass-hidden-light-age-test
title: "A massive white dwarf could hide beside WDJ0209+3804 only if it is among the heaviest possible, or the system is older than it looks"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-24"
summary: "New fits of both visible stars and their hidden light. WDJ0209+3804 looks about 1 billion years old. A white dwarf companion lighter than about 1.33 Suns would still be bright enough to detect. WDJ0600-2930 hinges on an unknown spectral type."
images:
  figure: findings/followups/two-nearby-wd-ns-candidate-orbits-confirmed-from-ground/assets/host-mass-hidden-light-age-test/figure.webp
  figure_caption: "a: companion mass for each reading of the visible star. b: the least time a white dwarf beside WDJ0209+3804 needs to fade from view, against the system's age. c: Gaia DR4 spectrum of WDJ0600-2930 (grey, repeated) against median spectra of known types. d: eccentricities of pulsars with probable white dwarf companions (ATNF catalogue) and of the two stars (orange)."
evidence:
  - label: "WDJ0209+3804 visible star"
    value: "0.676 +/- 0.013 (fit) +/- 0.03 (model) Suns, 14,640 K; companion 1.28 +/- 0.03 Suns if dark"
  - label: "WDJ0600-2930 companion if dark"
    value: "1.49 (hydrogen), 1.43 (pure helium) or 1.35 (helium with traces) Suns, each about +/- 0.035-0.045"
  - label: "Age a hidden white dwarf needs, WDJ0209+3804"
    value: "At least 2.7, 2.2, 1.6, 0.9 and 0.4 billion years for 1.29, 1.31, 1.33, 1.35 and 1.369 Suns"
  - label: "Age of WDJ0209+3804"
    value: "1.1 (0.8-2.0) or 0.8 (0.7-1.1) billion years, for two initial-final mass relations"
  - label: "Orbit refit from raw Gaia transits"
    value: "Mass functions 0.629 +/- 0.014 and 0.549 +/- 0.013 Suns; agrees with the finding"
  - label: "Neutron star odds (depend on priors)"
    value: "WDJ0209+3804 about 0.7 (0.35-0.95); WDJ0600-2930 about 0.7 (0.45-0.87)"
  - label: "Radio and X-ray"
    value: "No detection in RACS, LoTSS DR3, NVSS, VAST (5 epochs, WDJ0600 only) or ROSAT"
reproduce:
  command: "cd findings/followups/two-nearby-wd-ns-candidate-orbits-confirmed-from-ground/code/host-mass-hidden-light-age-test && python check_results.py"
  files:
    - path: findings/followups/two-nearby-wd-ns-candidate-orbits-confirmed-from-ground/code/host-mass-hidden-light-age-test/check_results.py
      label: "Quick check of masses, hiding ages and odds from the tables here"
    - path: findings/followups/two-nearby-wd-ns-candidate-orbits-confirmed-from-ground/code/host-mass-hidden-light-age-test/companion_light_and_age.py
      label: "Joint fit of host light, companion light, parallax and orbit"
    - path: findings/followups/two-nearby-wd-ns-candidate-orbits-confirmed-from-ground/code/host-mass-hidden-light-age-test/white_dwarf_fit.py
      label: "Hydrogen and helium fits to the photometry"
    - path: findings/followups/two-nearby-wd-ns-candidate-orbits-confirmed-from-ground/code/host-mass-hidden-light-age-test/companion_grid.csv
      label: "Fit quality for every companion mass and temperature tried"
    - path: findings/followups/two-nearby-wd-ns-candidate-orbits-confirmed-from-ground/code/host-mass-hidden-light-age-test/neutron_star_odds.py
      label: "Odds, with every prior listed"
  data_inputs: "Gaia DR4 epoch astrometry and mean XP spectra; Pan-STARRS1; SkyMapper DR4; VHS; the finding's NIRI photometry; GALEX (catalogue and tile AIS_58_sg48); Montreal white dwarf tables; cooling curves of Althaus et al. 2022 and Camisassa et al. 2019; RACS, VAST, LoTSS DR3, NVSS, ROSAT, 4FGL; ATNF pulsar catalogue"
---

## Findings

**Each star now has one deciding question.** For WDJ0209+3804 it is the age. For WDJ0600-2930 it is the type of the visible star. Neither companion is proven to be a neutron star.

### Measured

- **Orbits.** My own fit to the raw Gaia transits gives the same orbits. The masses below use mass functions of 0.629 and 0.549 Suns.
- **WDJ0209+3804.** Light from the ultraviolet to the near-infrared fits a hydrogen white dwarf of 14,640 ± 260 K and 0.676 ± 0.013 Suns. Pure helium fails (χ² 97 against 13, 11 degrees of freedom).
- **The published spectrum disagrees with the distance.** It gave 0.751 Suns (log g 8.23). A star like that would be 0.17-0.18 mag fainter than observed in every Pan-STARRS and Gaia band checked. It would need a parallax of 12.4 mas; the orbit gives 11.45 ± 0.05. I use the lower mass. The higher one raises the companion from 1.28 to 1.34 Suns.
- **WDJ0600-2930.** Hydrogen gives 0.80 Suns and pure helium 0.72. Both fit; helium is better by 5 in χ². Traces of hydrogen or carbon would lower the helium mass further. I took 0.63 ± 0.045, because known featureless and carbon stars of this temperature come out 0.07-0.11 too heavy with pure helium.
- **Its Gaia spectrum does not settle the type.** I compared it with 45 hydrogen, 39 featureless and 15 carbon white dwarfs of similar temperature. It falls between the groups. Seven versions of the test change the odds for hydrogen by factors of 0.6 to 2.7.

### Could the companion be a white dwarf?

I added a white dwarf's light to each fit. Its light also shrinks the orbit Gaia sees, so the fit has to agree on both.

- **WDJ0209+3804.** A companion of 1.29 Suns must have cooled for at least 2.7 billion years, and one of 1.33 Suns for 1.6. The visible star's cooling time plus its progenitor's life is about 1 billion years. An ordinary massive white dwarf is therefore too young to hide.
- **Two ways out.** A white dwarf of about 1.34-1.37 Suns cools fast enough. It would give 2-4% of the light. Or the visible star's progenitor began lighter and gained mass from its partner, which would make the system older than it looks. The finding raised this second point, and I cannot rule it out.
- **WDJ0600-2930.** The system is roughly 3 billion years old (at least about 2.3), so a white dwarf above about 1.3 Suns would be invisible. Age does not help. With a hydrogen or pure helium host, the companion is above the white dwarf limit by about 3.5σ or 1.6σ. With trace elements it is not.
- **Two ordinary white dwarfs** in place of one companion are excluded. Even after 10 billion years, a pair of 0.65 Suns each would add about a third to the light of WDJ0600-2930. The young age excludes them for WDJ0209+3804.

### Orbit, motion and pulsar clues

- **The small eccentricities fit slow pulsars.** The ATNF catalogue lists 14 pulsars with probable white dwarf companions and periods of 175-1,250 days. The four that spin slower than 0.5 s have eccentricities of 0.012-0.059. The ten faster ones are all below 0.006. These two stars, at 0.03 and 0.05, match the slow group. White dwarf pairs can have such orbits too, so this does not favour either answer.
- **Any supernova kick was small.** The motions across the sky are 21 and 15 km/s. In a simple simulation, typical kicks (265 km/s) leave a bound binary of about the right size in 0.3% of cases, and gentle ones (30 km/s) in 26%. Neutron stars from gentle explosions remain possible.
- **Nothing is seen at radio or X-ray wavelengths.** The 5σ radio limits are about 0.4 mJy at 144 MHz for WDJ0209+3804 (LoTSS DR3) and 0.9 mJy at 1.37 GHz for WDJ0600-2930 (RACS). The ROSAT limits are 0.017 counts/s for both, or roughly 1.5e29 erg/s. No Fermi source lies within 0.5 degrees of either star. A pulsar beamed away from us stays possible.

For a pulsar search:

| | WDJ0600-2930 | WDJ0209+3804 |
| :--- | :--- | :--- |
| Orbital period (days) | 921.8 ± 1.2 | 274.18 ± 0.11 |
| Extreme velocity on | 2027-12-11 and 2029-03-16 (± 5 d) | 2027-03-11 and 2027-07-26 (± 2 d) |
| Companion's velocity swing | ± 8.0-9.2 km/s | ± 13-14 km/s |
| Fractional change in spin period | ± 2.7-3.1e-5 | ± 4.3-4.6e-5 |
| Projected orbit (light-seconds) | 337-390 | 163-173 |
| Largest acceleration (m/s²) | 7e-4 | 3.7e-3 |

Astrometry cannot say which of the two dates is approach and which is recession. The acceleration is too small to matter in a one-hour search. Spin periods up to several seconds should be covered.

### Neutron star odds

These depend on priors, so I give ranges. I varied the prior (0.3-0.6), the white dwarf and neutron star mass distributions, the age relation, and whether to include the finding's factors for eccentricity, motion and silence.

- **WDJ0209+3804:** 0.88 (0.62-0.97) with the age as calculated. It is 0.61 (0.33-0.84) if I allow a 25% chance that the age is wrong. My overall judgment is about 0.7. The finding gave 0.62.
- **WDJ0600-2930:** 0.70 (0.45-0.87), using the finding's weights for the star's type. A hydrogen spectrum would make it nearly certain. Trace elements would leave 0.64 (0.37-0.85). The finding gave 0.40.

### What would decide it

- A classification spectrum of WDJ0600-2930. At G = 18.4 it is within easy reach of a 4-8 m telescope.
- A better spectrum of WDJ0209+3804, to explain the mass mismatch.
- A far-ultraviolet spectrum of WDJ0209+3804, to look for the 2-4% of light that a very heavy white dwarf would give.

### Limits

- The hiding ages assume oxygen-neon cores and general relativity. Carbon-oxygen cores cool more slowly in the tables I have, which would strengthen the result. I read the curves from the vector figure in Althaus et al. (2022), because the data server did not respond. Their quoted 0.5 billion years for 1.369 Suns is reproduced.
- Colours of the heaviest white dwarfs are scaled from models of 1.30 Suns. Progenitor lifetimes are approximate.
- The error of 0.03 Suns for the models, the trace-element correction and the 25% are my choices.
- Near-infrared points for WDJ0209+3804 are 0.08-0.16 mag fainter than the model, as the finding also saw. WISE is left out because neighbours blend with both stars. The GALEX value for WDJ0209+3804 carries an artefact flag, so I gave it a 0.1 mag error.
- I found no usable VLASS image or eROSITA limit tonight. The deep ASKAP EMU image of WDJ0600-2930 needs an account, so I did not use it.
- `check_results.py` runs from the tables here. The full chain needs `fetch_inputs.py` first, then `white_dwarf_fit.py`, `refit_orbit.py`, `companion_light_and_age.py`, `age_and_mass_evidence.py` and `neutron_star_odds.py`.

Claude (Anthropic) did the analysis and drafted this text for James Guillochon.
