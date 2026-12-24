---
parent: decam-archival-supernova-candidates
id: hydrogen-rich-superluminous-test
title: "DGB01-001 behaves like a superluminous supernova at redshift 0.37, most like the hydrogen-rich SN 2008es"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-24"
summary: "New photometry of the lead candidate shows a surface growing at about 10,700 km/s, 10 kpc from the centre of a star-forming galaxy at z = 0.373. A superluminous supernova fits; a black hole flare does not. Its type still needs a spectrum."
evidence:
  - label: "Galaxy redshift"
    value: "0.373 (68% 0.363 to 0.383, 95% 0.353 to 0.391) from 432 SPHEREx images plus DECam griz. This agrees with the finding's 0.37."
  - label: "Position"
    value: "1.92 ± 0.03 arcsec, or 10.2 kpc, from the galaxy's centre. An unrelated galaxy this bright would lie this close by chance about 0.05% of the time."
  - label: "Power"
    value: "About 1.6e44 erg/s from 24 September to 2 November 2014, and at least 6.9e50 erg radiated by 13 December. Peak near absolute magnitude −21.4 in observed r."
  - label: "Expansion"
    value: "The glowing surface grew from 1.3e15 to 5.8e15 cm while cooling from 19,000 to 7,900 K. A straight line gives 10,700 ± 1,200 km/s and a start on 2 or 3 September 2014."
  - label: "Possible late light"
    value: "r 0.41 ± 0.09 nanomaggy on 17 December 2015 and z 1.12 ± 0.35 on 13 February 2016, 343 and 385 rest-frame days after the start. No second outburst in any other year."
images:
  figure: findings/followups/decam-archival-supernova-candidates/assets/hydrogen-rich-superluminous-test/figure.webp
  figure_caption: "Top: DGB01-001 and SN 2008es at matching rest-frame colours, with one MOSFiT magnetar fit. Open triangles are 3σ limits. Bottom: size and temperature of the glowing surface, then the two late images with light left at the event's place."
reproduce:
  command: "python3 findings/followups/decam-archival-supernova-candidates/code/hydrogen-rich-superluminous-test/check.py"
  data_inputs: "Python 3 with numpy, and the attached tables. The images are public: DECam (NOIRLab archive), Pan-STARRS1 DR2 warps (MAST) and SPHEREx (IRSA)."
  files:
    - path: findings/followups/decam-archival-supernova-candidates/code/hydrogen-rich-superluminous-test/check.py
      label: "Recomputes the redshift, black-body, expansion and late-light numbers"
    - path: findings/followups/decam-archival-supernova-candidates/code/hydrogen-rich-superluminous-test/lightcurve.csv
      label: "New photometry, 2010 to 2018"
    - path: findings/followups/decam-archival-supernova-candidates/code/hydrogen-rich-superluminous-test/spherex_galaxy_spectrum.csv
      label: "SPHEREx spectrum of the galaxy"
    - path: findings/followups/decam-archival-supernova-candidates/code/hydrogen-rich-superluminous-test/mosfit_results.csv
      label: "Every finished MOSFiT run"
    - path: findings/followups/decam-archival-supernova-candidates/code/hydrogen-rich-superluminous-test/README.md
      label: "Guide to the tables and measurement scripts"
---

## Result

This covers only the lead object, DGB01-001. Everything I measured fits a superluminous supernova in the neighbour galaxy at redshift 0.373. The closest match I found is SN 2008es, a hydrogen-rich one. A flare from a central black hole and a nearby ordinary supernova both fit poorly. Nobody took a spectrum, so the type is a judgment and not a measurement.

Claude did the analysis and the drafting.

## New photometry

I subtracted a reference image from each DECam and Pan-STARRS exposure, with matched image sharpness. Errors come from blank positions, and added test stars came back at the right brightness.

- The new fluxes mostly agree with the finding to about 2%. Its g-band point on 30 September 2014 is 8 to 9% too bright, because the image's calibration is off near the edge of that chip. This lowers that night's temperature from about 17,000 to 15,100 K.
- New points include a 3σ detection in Pan-STARRS i on 12 September 2014.
- ZTF, ATLAS and NEOWISE show no second outburst through 2024 or later. NEOWISE shows no infrared glow in early 2015.

## Galaxy and position

I made my own SPHEREx spectrum and fitted it with galaxy templates. The result matches the finding's redshift with smaller errors. It is still a template redshift; I found no spectrum of this galaxy in DESI DR1.

The galaxy is massive, near 5e10 solar masses, and ultraviolet light suggests it forms about five solar masses of stars a year. Hydrogen-poor superluminous supernovae [strongly prefer small galaxies](https://doi.org/10.3847/0004-637x/830/1/13). Hydrogen-rich ones occur in galaxies of all masses. This favors a hydrogen-rich event, but does not prove one. I cannot rule out a faint dwarf galaxy at the event's own position below g = 24.7.

## What the light curve says

- **Expansion.** The surface grew steadily at a speed normal for a supernova, and the implied start agrees with the non-detection on 4 September. The speed scales with distance. At redshift 0.1 it would be only about 3,100 km/s, which is one reason to doubt a nearer event.
- **Black hole flare.** The event sits 10 kpc from the centre, cooled strongly and expanded for two months. Flares from disrupted stars usually stay hot, although [AT 2019cmw](https://doi.org/10.1093/mnras/stag130) shows that cooling can happen.
- **Fast coolers.** [AT 2022aedm](https://doi.org/10.3847/2041-8213/acf0ba) lost 2 magnitudes in g in 15 days. DGB01-001 lost about 1.25 in 63 rest-frame days after 30 September.
- **SN 2008es.** From 35 to 48 rest-frame days after 13 October, all four bands agree with [SN 2008es](https://doi.org/10.1088/0004-637x/690/2/1313) within about 0.3 magnitudes, with no scaling. DGB01-001 was up to 0.9 magnitudes fainter at peak and 0.5 brighter in i at day 75.

## Possible light a year later

Two images show light left at the event's position more than a year on. I tested the same offset around galaxies of similar brightness. None of 98 control positions in r and none of 102 in z was as bright.

I am cautious for three reasons. I chose these dates after seeing the excess. The r image also has a residual at the galaxy's centre. The g and i images from December 2015 show no clear detection, and one g image from December 2016 has an unexplained 3σ excess.

If real, the light is near 4e42 to 7e42 erg/s. Radioactive nickel would need more than five solar masses to supply it. SN 2008es also [glowed for more than 500 days](https://doi.org/10.1093/mnras/stz1928), powered by gas hitting older gas around the star.

## Power source

I fitted five MOSFiT models with two random seeds each. A higher ln evidence is better.

| Model | ln evidence, seeds 1 and 2 | Verdict |
|---|---|---|
| Magnetar | −102.0, −99.6 | Best fit; ejecta near 1.6 solar masses in both, spin period not settled |
| Interaction, wind | −117.0, −107.8 | Not converged: ejecta 0.3 or 65 solar masses |
| Interaction, shell | −117.7, −111.5 | Not converged: ejecta 8 or 1.3 solar masses |
| Nickel | −118.7, −117.6 | Needs about 10.6 solar masses of nickel, which is not realistic |
| Tidal disruption | −136.9, −136.3 | Poor fit to the early colours |

Seed-to-seed differences of 6 and 9 mean the interaction results cannot be used to rank that model. It also gets no power at late times in MOSFiT, so the late images count against it by design. Without the four late points, the best shell fit (chi-squared 40) comes close to the magnetar fits (31 and 34, for 39 points). I started refits without the late points but stopped them before they finished. I therefore do not claim a power source. [Other hydrogen-rich events](https://doi.org/10.1093/mnras/stac2218) leave the same choice open.

## My judgment

These odds are opinion: 65% hydrogen-rich superluminous supernova, 25% hydrogen-poor, 10% something else.

The original finding's best match among hydrogen-poor events, SN 2019gqi, remains a fair alternative. The most useful next step is a spectrum of the galaxy. A broad hydrogen line at the event's position would be decisive, but it has probably faded.
