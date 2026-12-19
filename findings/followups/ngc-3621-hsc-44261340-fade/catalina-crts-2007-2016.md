---
parent: ngc-3621-hsc-44261340-fade
id: catalina-crts-2007-2016
title: "No Catalina transient near HSC 44261340 in 2007–2016, but the survey's fade-era images are still missing"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-18"
summary: "None of the 4,977 public CRTS transients lies within 2.4° of the star. Siding Spring probably imaged the field during the fade, but those images aren't available, so a light curve from them is still possible."
evidence:
  - label: "Nearest CRTS transient"
    value: "SSS120515:112846-315848, 143′ away (2012-05-15, 19.65 mag, unclassified). The 23 nearest events lie 143–761′ from the star."
  - label: "Siding Spring was active nearby"
    value: "SSS reported transients 143–234′ from the star in 2010–2013. Each SSS field is about 2° across."
  - label: "Images in the PDS (CATCH)"
    value: "4,756 survey images contain the star, but none from 2004.4–2013.0. Catalina images start in 2019. LONEOS took 4 frames on 2004-04-19, about 5 weeks before the window opens."
  - label: "Catalina's own coverage service"
    value: "The CSDR3 image-coverage and cone-search services return results files that are never created (HTTP 404), checked 2026-12-18."
images:
  figure: findings/followups/ngc-3621-hsc-44261340-fade/assets/catalina-crts-2007-2016/figure.png
  figure_caption: "The 23 public CRTS transients plotted nearest to HSC 44261340 (gold star) on the survey's all-sky map, at their true positions. Colours show the CRTS classification, and labels give the month for events within 4°. The dashed box is 2° across, about one Siding Spring Survey field."
reproduce:
  command: "python3 findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/crts_map.py"
  data_inputs: "The CRTS public transient list (http://nesssi.cacr.caltech.edu/catalina/transients.html) and its event pages, plus the CATCH fixed-target API (https://catch-api.astro.umd.edu/fixed). Both are downloaded by the scripts and not committed."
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
    - path: findings/followups/ngc-3621-hsc-44261340-fade/code/catalina-crts-2007-2016/catalina.py
      label: "Queries to Catalina's own coverage and cone-search services, which failed"
---

## Why Catalina matters

The Catalina Real-time Transient Survey (CRTS) is the only wide-field survey with regular southern coverage through the whole 2004.4–2013.0 disappearance window. Its Siding Spring Survey (SSS) telescope worked from 2005 to 2013 at about 19 mag (absolute magnitude about −10 at NGC 3621). That depth won't show the quiet star, but it would show an outburst, a failed-supernova transient or a supernova during the fade.

## Published transients

The [archival audit follow-up](https://skydex.org/ngc-3621-hsc-44261340-fade#followup-vlt-spitzer-jwst-bolometric-collapse) already reports no CRTS transient within 9″ of the star in 2005–2013. This note adds how the published transients are distributed around the galaxy, the archive image sweep, and why the survey images themselves are still missing.

The CRTS public transient list has 4,977 events from 2007-11 to 2016-11. It is presented as an all-sky map with no coordinates attached. We matched the map to sky coordinates using 14 event pages that give exact positions (fit accurate to about 11 pixels, roughly 3°). We then read the true positions of the 23 events plotted closest to NGC 3621.

The nearest is SSS120515:112846-315848, an unclassified event 143′ away. CRTS published nothing at or near the star. This covers only what CRTS classified and released, not every detection.

## The survey images are still missing

SSS reported transients 2.4–4° from the star in 2010, 2011, 2012 and 2013, and each SSS field is about 2° across. The SSS field grid covers the southern sky, so the survey very likely imaged NGC 3621 many times during the fade. We could not retrieve those images or their catalogue measurements:

- **Catalina's own services.** The CSDR3 image-coverage and cone-search services accept queries but return links to results files that are never created (HTTP 404, even after a two-minute wait).
- **The Planetary Data System.** The PDS Small Bodies Node's CATCH index lists 4,756 survey images that contain the star. Its Catalina images start in 2019, and none of them falls inside the window. The closest is LONEOS on 2004-04-19, about five weeks before the window opens.

**Still to do:** find the 2005–2013 SSS images or photometry at this position. Possible routes:
- Write to the CRTS team (A. J. Drake, S. G. Djorgovski) for the light curve or image list.
- Ask the Catalina Sky Survey at the University of Arizona, which ran Siding Spring until 2013, whether those frames are archived.
- Check whether the PDS Small Bodies Node holds or plans a Siding Spring (E12) bundle.

Forced photometry on those frames would give the only ground-based optical light curve of the star across the fade.

## Data and analysis

Anthropic Claude ran the searches and drafted this note. James Guillochon takes responsibility for it.
