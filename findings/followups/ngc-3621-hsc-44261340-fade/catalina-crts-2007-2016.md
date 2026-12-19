---
parent: ngc-3621-hsc-44261340-fade
id: catalina-crts-2007-2016
title: "Siding Spring imaged HSC 44261340 on 94 nights in 2004–2013, but the frames are unreleased; no Catalina transient nearby"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-18"
summary: "None of the 4,977 public CRTS transients lies within 2.4° of the star. MPC pointing records show Siding Spring imaged it on 94 nights in 2004–2013 to about 19–20 mag, but those frames aren't public yet. A data request lists the nights."
evidence:
  - label: "Nearest CRTS transient"
    value: "SSS120515:112846-315848, 143′ away (2012-05-15, 19.65 mag, unclassified). The 23 nearest events lie 143–761′ from the star."
  - label: "Siding Spring frames on the star"
    value: "99 E12 frames on 94 nights, 2004-03-17 to 2013-07-06, from the MPC sky-coverage pointing files. 6–11 nights a year, including 43 in 2004–2007. Per-frame limits 18.5–20.1 mag (absolute −9.2 to −10.8 at NGC 3621)."
  - label: "Other Catalina-era frames"
    value: "Catalina Schmidt (703) 2008-04-06 to 20.0 mag, LONEOS 2004-04-19, LUSS 2007-01-28 (MPC pointings)."
  - label: "Images in the PDS (CATCH)"
    value: "4,756 survey images contain the star, but none from 2004.4–2013.0. Catalina images start in 2019. LONEOS took 4 frames on 2004-04-19, about 5 weeks before the window opens."
  - label: "Catalina's own coverage service"
    value: "Cone searches return empty pages even for well-covered fields, and the results folder has not been written to since 2023-06-26. The PDS Catalina bundle has no Siding Spring data; all telescopes start in 2019. Checked 2026-12-18."
images:
  figure: findings/followups/ngc-3621-hsc-44261340-fade/assets/catalina-crts-2007-2016/figure.png
  figure_caption: "The 23 public CRTS transients plotted nearest to HSC 44261340 (gold star) on the survey's all-sky map, at their true positions. Colours show the CRTS classification, and labels give the month for events within 4°. The dashed box is 2° across, about one Siding Spring Survey field."
reproduce:
  command: "python3 findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/crts_map.py"
  data_inputs: "The CRTS public transient list (http://nesssi.cacr.caltech.edu/catalina/transients.html) and its event pages, the CATCH fixed-target API (https://catch-api.astro.umd.edu/fixed), and the MPC sky-coverage pointing archive (https://www.minorplanetcenter.net/iau/data/skycov.tgz, 349 MB). All are downloaded by the scripts and not committed."
  files:
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/crts_map.py
      label: "Calibrate the transient sky map and read the nearest events' positions"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/crts_near.json
      label: "Nearest events with their true positions"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/crts_figure.py
      label: "Figure"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/catch_fixed.py
      label: "Survey images in the PDS that contain the star"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/catch_fixed_summary.json
      label: "CATCH results by survey"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/mpc_skycov.py
      label: "Find every survey frame in the MPC pointing files whose footprint contains the star"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/skycov_hits.csv
      label: "Frames containing the star, with dates and limiting magnitudes"
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/catalina.py
      label: "Queries to Catalina's own coverage and cone-search services, which failed"
---

## Why Catalina matters

The Catalina Real-time Transient Survey (CRTS) is the only wide-field survey with regular southern coverage through the whole 2004.4–2013.0 disappearance window. Its Siding Spring Survey (SSS) telescope, the 0.5 m Uppsala Schmidt (MPC code E12), worked from 2004 to 2013 at about 19–20 mag (absolute magnitude about −10 at NGC 3621). That depth won't show the quiet star, but it would show an outburst, a failed-supernova transient or a supernova during the fade.

## Published transients

The [archival audit follow-up](https://skydex.org/ngc-3621-hsc-44261340-fade#followup-vlt-spitzer-jwst-bolometric-collapse) already reports no CRTS transient within 9″ of the star in 2005–2013. This note adds how the published transients are distributed around the galaxy, the nights Siding Spring imaged the star, and why those images are still missing.

The CRTS public transient list has 4,977 events from 2007-11 to 2016-11. It is presented as an all-sky map with no coordinates attached. We matched the map to sky coordinates using 14 event pages that give exact positions (fit accurate to about 11 pixels, roughly 3°). We then read the true positions of the 23 events plotted closest to NGC 3621.

The nearest is SSS120515:112846-315848, an unclassified event 143′ away. CRTS published nothing at or near the star. This covers only what CRTS classified and released, not every detection.

## Siding Spring imaged the star on 94 nights

Asteroid surveys report the footprint of every frame to the Minor Planet Center, which publishes them as sky-coverage pointing files: four corner coordinates and a limiting magnitude per frame. E12 is one of the observers whose files are released. We tested every frame from 2003–2014 in that archive for whether its footprint contains the star.

99 E12 frames on 94 nights contain the star, from 2004-03-17 to 2013-07-06:

- **Every observing season is covered**, roughly December to July, with 6–11 nights a year and typical gaps of 1–3 weeks. That includes 43 nights in 2004–2007, the part of the window with almost no other red-band data.
- **Per-frame limits are 18.5–20.1 mag**, absolute −9.2 to −10.8 at NGC 3621. That is deep enough for the outburst a failed supernova is predicted to produce.
- **The blind spot is August to November**, when the galaxy is near the Sun. An outburst lasting a year or more would land on several frames; only one shorter than about five months could fall entirely in a gap.
- **Nobody is known to have searched these frames for a transient before 2010.** SSS transient alerts began around 2010; before that the frames were searched for asteroids.

The same files show one Catalina Schmidt (703) frame on 2008-04-06 (limit 20.0), LONEOS on 2004-04-19 and LUSS on 2007-01-28.

## The frames are not public

We could not get the images or measurements from any public route:

- **Catalina's own services.** The CSDR3 cone search returns an empty page for every position, including well-covered fields such as COSMOS, and its results folder has not been written to since 2023-06-26. The image-coverage service returns links to files that are never created (HTTP 404). Its catalogue of single-epoch detections, which would hold an outburst, sits behind the same service.
- **The Planetary Data System.** Every folder of the PDS Catalina bundle (gbo.ast.catalina.survey) starts in 2019, for telescopes 703, G96, I52, V00 and V06. The bundle overview says the Siding Spring (E12) legacy holdings will be added in a later phase of Catalina's archive reprocessing, with no date given. CATCH, which indexes that bundle, finds 4,756 images containing the star and none inside the window.
- **VizieR and the Wayback Machine.** The four CRTS catalogues on VizieR have nothing within 2′ of the star, and no archived copy of the query services exists.

## Data request

These details are for a request to the Catalina Sky Survey archive team (University of Arizona) and the CRTS team (A. J. Drake, S. G. Djorgovski, Caltech). Anyone with access to the frames is welcome to use them.

```text
Target:      HSC 44261340 in NGC 3621
Position:    RA 169.553735, Dec -32.828286 (ICRS) = 11:18:12.90 -32:49:41.8
Wanted:      E12 frames containing the position (a 10' cutout is enough),
             calibrated, or raw plus calibrations. Highest priority 2004-2008.
             Also the 703 frame of 2008-04-06.
Looking for: an optical outburst of ~18-21 mag lasting months.

E12 nights (UT, from MPC pointing files; per-frame limiting mag in brackets)
2004: 03-17 03-24 04-01 04-08 04-13 04-21 05-02 05-06 05-16 07-16   [18.5-19.5]
2005: 03-05 03-12 03-13 03-31 04-09 04-20 05-01(x2) 05-16 05-30 11-30 12-22   [18.5-19.5]
2006: 01-25 03-11 03-26 04-06 04-26 05-04 05-21 05-27 06-13 07-07 12-15   [19.3-19.5]
2007: 01-20 02-19 03-10 03-22 03-28 04-05 04-19 05-06 05-20 07-06 12-10   [18.9-19.6]
2008: 01-13 02-09 02-16 03-01 05-03 05-12 05-28 06-05 07-05 07-14 12-10   [18.9-19.6]
2009: 01-24 02-05 02-23 03-05 03-17 03-25 04-01 04-17 04-28 05-17 06-22   [18.9-19.9]
2010: 01-21 02-10 03-08 03-19 04-11 04-21 05-11 06-14 07-04   [18.9-19.6]
2011: 02-04(x2) 03-01 03-27 04-22 05-03 05-27 06-26   [19.3-20.1]
2012: 02-13 03-15 04-11 04-26 05-15 06-14 12-12   [19.3-19.6]
2013: 03-07 03-24 04-05 04-24(x4) 05-07 07-06   [18.9-19.6]
```

Forced photometry on these frames, with a 2013 or later frame as the reference, would give the only ground-based optical light curve of the star across the fade.

## Data and analysis

Anthropic Claude ran the searches and drafted this note. James Guillochon takes responsibility for it.
