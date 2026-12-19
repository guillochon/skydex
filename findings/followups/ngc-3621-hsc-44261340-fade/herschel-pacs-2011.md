---
parent: ngc-3621-hsc-44261340-fade
id: herschel-pacs-2011
title: "Herschel PACS saw no far-infrared source at HSC 44261340 in January 2011, but too shallowly to test the dust models"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-18"
summary: "KINGFISH PACS maps from 2011-01-08, inside the 2004–2013 window, show nothing at the star: below 38 mJy at 70 μm (3σ). The galaxy's far-infrared emission sets this limit, which is about 100 times above the larger 70 μm dust-model prediction."
evidence:
  - label: "Data"
    value: "Herschel PACS 70/100/160 μm scan maps, KINGFISH (obsids 1342212630–1342212633, 2011-01-08), Scanamorphos v16.9 maps from IRSA"
  - label: "At the star"
    value: "+0.0σ at 70 μm, +1.2σ at 100 μm, +0.3σ at 160 μm, against 300 random apertures 12–40″ away"
  - label: "3σ point-source limits"
    value: "70 μm < 38 mJy, 100 μm < 168 mJy, 160 μm < 722 mJy. At 6.64 Mpc, νL_ν(70 μm) < 8.5 × 10³⁹ erg/s (about 2 × 10⁶ L☉)"
  - label: "Dust models"
    value: "The two models in multiband-fade-and-dust-models predict 0.006 and 0.37 mJy at 70 μm, about 6,400 and 100 times below the limit"
images:
  figure: findings/followups/ngc-3621-hsc-44261340-fade/assets/herschel-pacs-2011/figure.png
  figure_caption: "Herschel PACS 70, 100 and 160 μm KINGFISH maps from 2011-01-08. Each panel is 90″, north up, east left. Blue ticks mark HSC 44261340, and white circles show the beam FWHM. The bright emission to the east is the inner disk of NGC 3621."
reproduce:
  command: "python3 findings/followups/ngc-3621-hsc-44261340-fade/code/herschel-pacs-2011/pacs_limits.py"
  data_inputs: "KINGFISH PACS Scanamorphos v16.9 maps from IRSA (https://irsa.ipac.caltech.edu/data/Herschel/KINGFISH/galaxies/NGC3621/PACS/), downloaded by the script and not committed."
  files:
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/herschel-pacs-2011/pacs_limits.py
      label: "Download the maps, measure at the star, compare with the dust models"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/herschel-pacs-2011/pacs_figure.py
      label: "Figure"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/herschel-pacs-2011/pacs_limits.json
      label: "Measurements and limits"
---

## What we checked

The [dust-models follow-up](https://skydex.org/ngc-3621-hsc-44261340-fade#followup-multiband-fade-and-dust-models) shows that two dust models fit the 2024 Webb fluxes equally well. Their 70 μm predictions differ by a factor of about 62. Herschel imaged NGC 3621 at 70–160 μm on 2011-01-08 for KINGFISH, inside the 2004.4–2013.0 window. This is the only far-infrared imaging of the field at better than 6″ resolution.

We measured point-source fluxes in 6″, 7″ and 12″ apertures at 70, 100 and 160 μm, with a 20–30″ sky annulus and approximate PACS encircled-energy corrections. The noise is the scatter of the same measurement at 300 random positions 12–40″ from the star. It is dominated by structure in the galaxy's far-infrared emission.

## Result

Nothing is detected at the star: +0.0σ, +1.2σ and +0.3σ at 70, 100 and 160 μm. The 3σ limits are 38, 168 and 722 mJy. At 6.64 Mpc the 70 μm limit is νL_ν < 8.5 × 10³⁹ erg/s, about 2 × 10⁶ L☉. This rules out only a very bright far-infrared source, such as a massive dust echo, in January 2011.

The limit cannot separate the two dust models. The single 297 K blackbody predicts 0.006 mJy at 70 μm, and the 314 K + 60 K model predicts 0.37 mJy. These lie about 6,400 and 100 times below the limit. If disk-wide random apertures (45–110″ from the nucleus) are used instead, the 70 μm limit rises to 105 mJy. A useful far-infrared test of the cold-dust component would need roughly 100 times better sensitivity at arcsecond resolution, which no current facility provides at 70 μm.

## Limits

These measurements use approximate encircled-energy fractions (0.68–0.71), so the limits carry roughly 10% systematic uncertainty. That does not affect the conclusion. The 2010 SPIRE maps (250–500 μm, 18–36″ beams) are coarser still and were not measured.

## Data and analysis

The data come from Herschel, an ESA space observatory with science instruments provided by European-led Principal Investigator consortia and with important participation from NASA. KINGFISH maps were obtained from IRSA. Anthropic Claude ran the measurements and drafted this note. James Guillochon takes responsibility for it.
