---
parent: de-circini-1929-outburst
id: dasch-century-search
title: "3,837 Harvard plates show no other eruption near DE Cir; regular recurrence within 9 yr is excluded; 1929 fade traced to day 92"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-23
summary: "Image search of 3,837 DASCH plates (1889-1989) finds one eruption, 1929. The plates would catch about 25% of such events, so average intervals under about 5 yr are excluded and 15 yr or more is allowed. The 1929 nova is traced to B 17.2."
reproduce:
  command: python3 findings/followups/de-circini-1929-outburst/code/dasch-century-search/check.py
  files:
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/check.py
      label: Recomputes events, false-event rate, recovery and recurrence limits from the tables (about 20 s, numpy)
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/plates.csv
      label: 3,837 usable plates with depth, threshold and value at the target
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/recovery.csv
      label: Recovery of real stars by magnitude on each plate
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/controls.csv
      label: Values above threshold at the 400 blank positions
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/results.json
      label: Output of check.py
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/fetch.py
      label: "Full pipeline, step 1: exposure list, catalogues and cutouts"
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/catalogue.py
      label: "Step 2: photographic B for Gaia stars"
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/run_search.py
      label: "Step 3: runs both search passes on every cutout"
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/search.py
      label: First search pass
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/rescue_search.py
      label: Second pass for trailed or out-of-focus plates
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/analyse.py
      label: "Step 4: event rule and blank positions"
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/recur.py
      label: "Step 5: injected eruptions (recur.py all.jsonl 1.2 4)"
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/recur.json
      label: Output of recur.py, source of the quoted recurrence numbers
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/make_tables.py
      label: Writes the three tables from the full search output
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/tail29.py
      label: Forced photometry of the 1929 fade
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/tail29_bins.json
      label: Output of tail29.py
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/astrometry_1929.py
      label: Position on the three April 1929 plates
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/astrometry_1929.json
      label: Output of astrometry_1929.py
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/astrometry_2003_display.py
      label: Position on Monard's 2003 display image (mon1.gif)
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/astrometry_2003_display.json
      label: Output of astrometry_2003_display.py
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/counterpart.py
      label: Gaia DR4, SMARTS and XMM-Newton checks of the present star
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/counterpart.json
      label: Output of counterpart.py
    - path: findings/followups/de-circini-1929-outburst/code/dasch-century-search/make_figure.py
      label: Figure
  data_inputs: "DASCH DR7 cutouts via daschlab 1.1.2 (about 7 GB, public, not redistributed), Gaia DR3 and DR4, APASS, SMARTS Nova Atlas, XMM-Newton 0555690901, archived VSNET display image mon1.gif"
images:
  figure: findings/followups/de-circini-1929-outburst/assets/dasch-century-search/century-search.webp
  figure_caption: "Top: the 1929 eruption on the plates. Lower left: both fades in B, with 1929 shifted in time to match at B 10.3; the dashed line joins 2003 points with no data between them. Lower right: share of simulated eruptions recovered, by year."
evidence:
  - label: Plates searched
    value: "3,837 usable plates on 2,449 nights, 1889.5-1989.7, out of 5,345 cutouts; median 90% depth B 12.2"
  - label: Eruptions found
    value: "One: 1929 (11 plates above 1.2× threshold, strongest 4.8×)"
  - label: False alarms
    value: "53 of 392 clean blank positions give at least one event per century under the same rule; none has more than 10 plates"
  - label: Chance of catching an eruption
    value: "24.9% (1929 shape) and 26.4% (2003 shape), averaged over 1889.5-1989.75; 0% in 1955-1969"
  - label: Random recurrence
    value: "Mean interval longer than 5.3-5.6 yr (95%)"
  - label: Regular recurrence
    value: "9.3 yr or shorter excluded at 95%; 18.6 yr allowed (17-20% chance of missing every eruption)"
  - label: New 1929 photometry
    value: "B 16.1 (day 57), 16.5 (day 73, 6.9σ), 17.2 (day 92, 2.7σ)"
  - label: 1929 position
    value: "0.32-0.53″ from P, 1.54-1.72″ from NW; 68% of control stars within 0.71-0.79″"
  - label: 2003 display position
    value: "0.48-0.56″ from P, 1.66-1.72″ from NW; 68% of reference stars within 0.32-0.34″"
---

## Findings

The parent finding measured plates from around March 1929 plus a few comparison plates. We searched the rest of the Harvard record of this field for other eruptions, measured what the search would have missed, and repeated the main 1929 and 2003 measurements with separate code. P is the proposed counterpart and NW its neighbour 1.8″ away, as in the parent.

**No other eruption was found.** DASCH lists 5,362 exposures of the field with an astrometric solution, and we obtained 5,345 cutouts. We aligned each one to Gaia, ran a matched filter at P, and set the threshold from 400 blank positions on the same plate. 3,837 plates were usable. An event needs two plates above 1.2 times the threshold within 30 days, or one plate above 4 times. We fixed this rule on the first 490 plates analysed (1889-1930) before looking at the others; that subset includes the 1929 eruption.
- The target gives one event, in 1929, on 11 plates.
- The same rule gives at least one false event at 53 of 392 clean blank positions (14%). Eight more positions were set aside because they exceed threshold on over 2% of plates, as a persistent faint source would. A single weak event would therefore not have been convincing. The 1929 one is: it is seen on 11 plates and in the images.
- Nine other plates have an isolated mark above 1.2 times the threshold. Seven would mean B 10.3-12.5, and each is contradicted by 3 to 19 deeper plates within 10 days that show nothing. The other two (mf11642 in 1928, rb01608 in 1931) are at B ≈ 15.7-15.8, near the plate limit. They look like blending with the faint star 17″ to the west, and no deeper plate within 10 days tests them.

**What the plates would have caught.** We placed eruptions with the 1929 and 2003 light curves at 12,000 random dates each and gave them the measured signals of real stars of the same brightness on the real plates. The search recovers 24.9% (1929 shape) and 26.4% (2003 shape). The rate is 48-70% in 1930-1949, 4-40% in the other covered five-year bins, and zero in 1955-1969, because no usable plate exists between mid-1954 and mid-1970. Eruptions one magnitude fainter are recovered 17-18% of the time.

**Recurrence times.**

| Eruptions 1929-2003 evenly spaced by | Chance that the plates missed all the others (1929 / 2003 shape) |
|---|---|
| 74.6 yr | no others expected in the plate years |
| 37.3 yr | 90% / 89% |
| 24.9 yr | 59% / 60% |
| 18.6 yr | 20% / 17% |
| 12.4 yr | 13% / 17% |
| 10.7 yr | 6% / 7% |
| 9.3 yr | 3% / 3% |

- For regular eruptions, intervals of 9.3 yr or less are excluded at 95%. Each date was allowed to drift by about 10% of the interval per cycle.
- For eruptions at random times, one detection gives a mean interval above 5.3 yr (1929 shape) or 5.6 yr (2003 shape) at 95%.
- The plates do not test the 74.6 yr interval, and they say nothing about 1990-2003.

**The 1929 images are real and in the right place.** The blind search recovers the nova on RB00213 (March 19, B ≈ 10.3) and on the three April 3-4 plates. MF12900 (March 15) shows nothing, with a 90% depth of B 15.9; the parent quotes 15.5. From 45 control stars on the April plates we get 0.32-0.53″ from P and 1.54-1.72″ from NW, depending on the plate model. The parent has 0.33″ and 1.73″. Of the control stars, 7-9% miss their true position by at least the distance to NW, so 1929 favours P but does not exclude NW.

**New: the 1929 nova can be followed for three months.** We measured the flux at P on 204 deep plates and compared it with 62 plates taken before the eruption and with the 400 blank positions.
- Day 57 after March 19: B 16.1 (4.6σ, one plate).
- Day 73: B 16.5 (6.9σ, six plates). None of 400 blank positions is as bright.
- Day 92: B 17.2 (2.7σ, five plates; 3 of 400 blank positions are as bright).
- Day 115 and later: not detected.

Shifted in time to match at B 10.3, the 1929 points stay within about 0.8 mag of the 2003 decline. This is weak support for a common star: many fast novae fade alike, and the 2003 curve has no data between days 17 and 161.

## Is it the same star as 2003?

The evidence now points more clearly to P for 2003, but it does not prove that both eruptions came from it.
- **Display image.** Our separate fit to Monard's archived image, with about 70 Gaia reference stars, puts the 2003 nova 0.48-0.56″ from P and 1.66-1.72″ from NW. This agrees with the parent.
- **Published coordinates.** Monard's position is 1.46″ from P and 1.05″ from NW. His [report](https://warp.ndl.go.jp/web/20140509164358/http://vsnet.kusastro.kyoto-u.ac.jp/vsnet/Novae/ncir03.html) quotes errors of 0.1-0.2″, so at that precision it fits neither star and cannot select NW.
- **Later light.** The [SMARTS Nova Atlas](https://arxiv.org/abs/1209.1583) shows He II 4686 emission in October 2003 and again in mid-2004, when the star had faded to about V 17.4. That matches P; NW is G 19.4. The slit does not separate the two.
- **Ultraviolet.** The source in the February 2009 XMM-Newton Optical Monitor data lies 0.27″ from P and 1.42″ from NW after a frame correction from 352 Gaia matches (68% within 0.32″).
- **Gaia DR4.** P varies (G 16.5-17.1) and has the third-highest cataclysmic-variable probability (0.30) of 24,577 classified variables within 0.5°. NW is not flagged as variable.

We found no public image from October 2003 to March 2004 sharp enough to separate the pair. Monard's or Liller's original frames remain the best test.

**Inferred, not measured:** strong He II and a blue, variable remnant would suit a recurrent nova, but ordinary old novae show them too. We also looked for the 1.66971 d period [claimed from TESS](https://doi.org/10.3847/2515-5172/ade5a5). It does not appear in 118 Gaia DR4 epochs (p = 0.81) or in 170-212 SMARTS points per band (p ≥ 0.17). A small-amplitude signal could still be hidden by the star's flickering.

![1929 image sequence, light curves and recovery by year](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/de-circini-1929-outburst/assets/dasch-century-search/century-search.webp)

## Limits

- 1,508 of the 5,345 cutouts were not usable, nearly all because they could not be aligned. Among them is RB00245 (April 6, 1929), which the parent aligned by hand, so we did not check that detection.
- Half the plates reach only B 12.2 or shallower, so they see an eruption for a few days at most.
- Recovery falls for stars over 5 mag brighter than the plate limit because the emulsion saturates. The simulation includes this effect.
- The simulated 1929 shape starts at the first detection. The true peak may have been earlier and brighter, which would raise the recovery a little.
- Magnitudes are approximate photographic B on a scale built from Gaia colours and APASS (scatter 0.07 mag). The 2003 curve is V + 0.39, using one measured colour from October 11.
- The forced photometry is made at P and cannot tell P from NW.
- `check.py` uses half-magnitude steps and gives 23% and 27% recovery and mean intervals of 4.9 and 5.8 yr. The quoted values come from the full run in `recur.json`.

## Data and reproduction

The command above recomputes the search result and the recurrence limits from the committed tables. To rebuild from the public scans, run the steps in the file list in order inside the code folder; this takes a few hours. Plate images are not redistributed. The parent finding by Joshua Wicoff supplied the identification of the 1929 eruption and the P and NW positions. Claude (Anthropic) wrote the code, ran the analysis and drafted this text for James Guillochon. No person has independently checked the plate images.
