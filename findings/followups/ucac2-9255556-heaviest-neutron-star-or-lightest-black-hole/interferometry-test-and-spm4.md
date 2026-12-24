---
parent: ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole
id: interferometry-test-and-spm4
title: Infrared interferometry could find or rule out nearly all stellar alternatives; old SPM4 positions agree with the orbit
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: The companion should sit 11-17 mas west of the giant in 2027, and ordinary stars would be 3.7-5.9 mag fainter in K, within what VLTI/GRAVITY reached on Gaia BH3. SPM4 positions from about 1974 and 2006 agree with the orbit but are too coarse to narrow it.
images:
  figure: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/assets/interferometry-test-and-spm4/figure.webp
  figure_caption: "Left: predicted place of the companion next to the giant in spring 2027, coloured by orbital period. Middle: how much fainter than the giant a stellar companion would be in the K band (finding's nominal population model). Dashed line: contrast limit reached with GRAVITY on Gaia BH3. Right: odds now and after a blank result at that limit, for two assumed neutron-star rates."
evidence:
  - label: Predicted companion offset, 2027.25
    value: 13.8 mas (68% 10.9-16.7; 95% 8.6-19.6) at position angle 270 deg (68% 266-274); 12.7-15.3 mas medians for the finding's four other orbit runs
  - label: Predicted K-band contrast of stellar companions
    value: two stars 3.7-4.7 mag, three stars 4.0-5.3, white dwarf(s) with star(s) 4.1-5.9 (95%); three 0.74 Msun dwarfs 4.9 mag
  - label: Precedent
    value: VLTI/GRAVITY reached 6.8 mag on Gaia BH3 (Ks 9.08, companion 18 mas away; Kervella et al. 2025); this giant has Ks 9.24
  - label: What a blank result to 6.8 mag would do
    value: nominal model, single NS/BH 0.6% to 30%, white dwarfs only 1% to 51%; higher neutron-star rate, single NS/BH 2.7% to 48%
  - label: SPM4 test (about 1974 and 2006)
    value: chi2 1.1 for 4 numbers against the orbit's prediction; errors 63 and 35 mas from 288 matched control stars; P 39 to 37 yr, M2 2.39 to 2.36 Msun (no real gain)
  - label: Archival spectra
    value: none in SDSS DR20 (star is on SDSS-V target lists) or among ESO raw files; the only pre-Gaia velocity found remains RAVE 2012
reproduce:
  command: mkdir run && cd run && for s in fetch spm4_tie orbit_forecast kband_odds; do python ../findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/$s.py; done
  files:
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/fetch.py
      label: Downloads the finding's Zenodo code, SPM4, Gaia DR4 and the dwarf-star table
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/spm4_tie.py
      label: Local tie of SPM4 to Gaia DR4 with control stars
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/orbit_forecast.py
      label: Predicted old positions, SPM4 test, and companion offset forecast
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/kband_odds.py
      label: K-band brightness of every simulated companion and the odds after a blank result
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/figure.py
      label: Figure
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/spm4_controls.csv
      label: SPM4 minus Gaia offsets for the target (first row) and 288 controls
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/orbit_forecast.json
      label: Orbit forecast numbers
    - path: findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/kband_odds.json
      label: Odds for nine prior sets
  data_inputs: "Finding's code and posterior draws (doi:10.5281/zenodo.25217392), SPM4 (VizieR I/320), Gaia DR4 gaia_source, Mamajek dwarf table, SDSS DR20 SkyServer, ESO raw archive"
---

## Result

The finding asks for deep optical spectra to look for hidden stars. There is a second test that does not depend on how fast an inner pair moves: **look for the companion's light directly with infrared interferometry.** The companion is now far enough from the giant, and any ordinary stars in it would be bright enough. The finding does not discuss this test.

This is a forecast. It does not change today's odds. No observation has been requested.

## Where the companion should be

I used the finding's own 10,000 published orbit draws (adopted run, first 4,000 used).

- In spring 2027 the companion should be 13.8 mas from the giant (68%: 10.9-16.7), almost due west (position angle 270 deg, 68%: 266-274).
- It stays near 14 mas through 2030, but the range widens.
- The finding's other four runs (no colour term, free colour term, no RAVE) give medians of 12.7-15.3 mas.
- The separation follows the period: about 9 mas for 10-25 yr, 13 mas for 32-40 yr, 17 mas for 60-100 yr. If the companion is seen, one position would narrow the period a lot.

## How bright stars would be

I reran the finding's population model and gave each simulated star a K magnitude from the Mamajek dwarf table. My runs return the finding's published odds within Monte Carlo noise (for example 0.0062 against 0.0062 nominal).

| Companion | Odds now (nominal) | Fainter than the giant in K (95%) |
|---|---|---|
| Two stars | 45% | 3.7-4.7 mag |
| Three stars | 30% | 4.0-5.3 mag |
| White dwarf(s) with star(s) | 23% | 4.1-5.9 mag |
| White dwarfs only | 1% | dark |
| Single neutron star or black hole | 0.6% | dark |

[Kervella et al. (2025)](https://doi.org/10.1051/0004-6361/202453535) observed Gaia BH3 with GRAVITY on the four 8-m telescopes. That is a very similar case: a giant with Ks = 9.08 and a companion 18 mas away. They saw nothing down to 6.8 mag. Here the giant has Ks = 9.24.

## What each outcome would mean

- **Light seen at the predicted place:** the companion contains at least one star, so it is not a single dark object. A neutron star or black hole paired with a star would still be possible. The position would also measure the orbit directly.
- **Nothing seen to 6.8 mag:** two or three ordinary stars are ruled out. In the nominal model the odds become 30% single neutron star or black hole and 51% white dwarfs only. With the finding's higher, Gaia-calibrated neutron-star rate they become 48% and 17%.
- Across nine sets of priors, a blank result gives a single neutron star or black hole 3-55%. The lowest value comes from letting white dwarfs in the inner pair be heavy. **A blank result cannot tell a neutron star from a pair of heavy white dwarfs.**
- A blank result to only 5.5 mag would still remove 99% of the three-star cases, but about 10% of the white-dwarf-plus-star cases would survive.

## Old positions: consistent, but no help

The finding used four old positions. I tested one it left out: the SPM4 catalogue, which combines plates from about 1974 with CCD images from about 2006.

- I tied SPM4 to Gaia DR4 with stars within 0.3 deg. The errors come from 288 stars of similar brightness and colour, each left out of its own fit: 63 mas in 1974 and 35 mas in 2006.
- I predicted the position first, from the orbit with all old positions removed. SPM4 agrees: chi2 = 1.1 for 4 numbers. The target's offsets are ordinary compared with the controls.
- This does not prove the orbit. A star moving in a straight line fits SPM4 as well.
- Adding SPM4 moves the period from 39.1 to 37.0 yr and the mass from 2.39 to 2.36 Msun, far inside the errors. I do not recommend changing the finding's values.
- The orbit's own 68% range for 1974 is only 23 mas wide in right ascension. Plates would need errors of about 10 mas to help. The 1998 and 2006 predictions are tighter still (about 2-6 mas).

## Search for spectra

- SDSS DR20 has no spectrum of this star (APOGEE or BOSS). The star is on SDSS-V target lists, including short-period velocity and TESS red-giant programmes, so spectra may come later.
- The ESO archive lists no raw exposures pointed at the star. The same query finds 17 GRAVITY, 21 ESPRESSO and 28 UVES files for Gaia BH3.

## Limits

- The 6.8 mag limit was reached on a different star at 18 mas. The limit here could be worse, and the search area is larger because the position is less certain.
- The odds come from the finding's population model and its assumed rates, not from new data.
- The first-plate date (1974.2) and CCD date (2006.4) of SPM4 are inferred from the catalogue's epochs and errors, not read from plate logs.
- Star brightness comes from an average dwarf sequence. Coeval stars near the turn-off would be brighter and easier to see.

*AI disclosure:* Claude (Anthropic) did the analysis and drafting, working for James Guillochon.
