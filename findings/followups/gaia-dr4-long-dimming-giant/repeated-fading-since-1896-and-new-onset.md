---
parent: gaia-dr4-long-dimming-giant
id: repeated-fading-since-1896-and-new-onset
title: The giant has faded before, about every 22.5 years, and it is fading again now
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-24
summary: Harvard plates show the same star fading in 1935-36 and recovering about 1947-50. ATLAS shows a new fading since the end of 2024. One period, 22.1-22.6 years, fits every epoch from 1896 to 2026. Its own dust fits; a companion's disc does not.
reproduce:
  command: python3 findings/followups/gaia-dr4-long-dimming-giant/code/repeated-fading-since-1896-and-new-onset/period.py
  files:
    - path: findings/followups/gaia-dr4-long-dimming-giant/code/repeated-fading-since-1896-and-new-onset/period.py
      label: Period test and random-history control
    - path: findings/followups/gaia-dr4-long-dimming-giant/code/repeated-fading-since-1896-and-new-onset/epochs.csv
      label: Brightness at every epoch, 1896-2026
    - path: findings/followups/gaia-dr4-long-dimming-giant/code/repeated-fading-since-1896-and-new-onset/plates_all_phot.csv
      label: Photometry of each Harvard plate, with a constant neighbour
    - path: findings/followups/gaia-dr4-long-dimming-giant/code/repeated-fading-since-1896-and-new-onset/atlas_seasons.csv
      label: ATLAS fluxes by quarter, with controls
    - path: findings/followups/gaia-dr4-long-dimming-giant/code/repeated-fading-since-1896-and-new-onset/README.md
      label: What every file holds
  data_inputs: "DASCH DR7 plates, UK Schmidt plates, DENIS, 2MASS, time-resolved unWISE, DECam, SkyMapper DR4, Gaia DR4 epoch data, ASAS-SN, ATLAS forced photometry"
images:
  figure: findings/followups/gaia-dr4-long-dimming-giant/assets/repeated-fading-since-1896-and-new-onset/figure.webp
  figure_caption: "Top: brightness from 1896 to 2026. Bottom: the 1902-2000 points (blue) moved forward by whole steps of 22.5 years onto the modern light curve. 0 is the star's normal light."
evidence:
  - label: Earlier fading
    value: "Normal on 18 Harvard plates in 1935.3-1935.6 (-0.10 mag); 1.2 mag fainter on 18 plates in 1936.2-1936.4; about 2 mag or more in 1939-1944"
  - label: New fading
    value: "ATLAS orange 0.5-0.8 mag fainter since 2025.0, normal until September 2024; blank points and comparison stars steady"
  - label: Period
    value: "22.1-22.6 yr fits all epochs; random on/off histories do as well 2% of the time, fairly regular ones 13%"
  - label: Cause
    value: "Faint for more than half of each cycle, equally from 0.4 to 4.6 µm: favours the star's own dust, not a companion's disc in transit"
---

**In short.** This was not a single event. The star also faded in the 1930s and had been faint in the 1920s. It started to fade again at the end of 2024. The record since 1896 fits a cycle of about 22.5 years, in which the star is faint for more than half the time.

Claude (Anthropic) did the analysis and the drafting for James Guillochon.

"Fainter" below means relative to the star's normal light, G 15.18 in 2019.

## When did the dimming start?

**This episode.** The star was already about 2 mag down in February 2010. 2MASS had it 0.3 mag down in February 2000, and DENIS had it normal in April 1999. The start falls between 2000 and 2010. No image was found that narrows this.

**The one before.** I measured the star on 202 cutouts of Harvard plates (DASCH), fitting it together with its neighbours. Each plate was calibrated with field stars of the same colour.

| Years | Plates | Result |
|---|---|---|
| 1896.45 | 1 | about 1.2 mag fainter, or more (signal only 1.4σ) |
| 1902.49 | 1 | 0.65 ± 0.35 |
| 1924.5–1926.5 | 34 | 1.3 to 0.9 fainter |
| 1931.4–1935.6 | about 50 | normal |
| 1936.2–1936.4 | 18 (A series) | 1.22 ± 0.12 |
| 1937.3–1937.5 | 16 (A series) | 0.96 ± 0.12 |
| 1938.3–1938.5 | 8 (A series) | 1.72 ± 0.12 |
| 1939–1944 | 23 | about 2 or more, often not detected |
| 1948–1950 | 13 | 1.25 to 0.2, mostly near 0.8 |

- The fall came between August 1935 and March 1936.
- A constant star of G 15.86 on the same plates stayed within 0.1 to 0.4 mag of its expected value and shows no matching change.
- The separate DASCH pipeline magnitudes show the same step, 16.1 to 17.0.
- Later plates and surveys: normal in 1979.42 (−0.06 ± 0.14), 0.32 ± 0.09 fainter in 1997.32.

**The one now.** ATLAS difference images show the star steady from 2022 to September 2024. By January 2025 it had lost 1.7 mJy in orange light, and it stays 1.5 to 2.0 mJy down through September 2026. That is 0.5 to 0.8 mag. In cyan light it is 0.4 to 0.6 mag. The two blank points moved by at most 0.18 mJy and the two comparison stars by at most 0.04 mJy. The bright neighbour 8″ away left a residual of the opposite sign: 0.1 to 0.4 mJy in orange, but up to 1.2 mJy in cyan in 2026, so the cyan depths for 2026 are uncertain. ASAS-SN shows a drop of about 0.45 mJy at the same time in three cameras, in an aperture that blends the two stars.

## Does it repeat?

I called each season bright or faint, with 0.6 mag as the divide, and asked which periods between 5 and 60 years put all the faint seasons in one unbroken part of the cycle.

- Only **22.1 to 22.6 years** works. Divides from 0.5 to 0.9 mag gave 22.1 to 22.8 years. Dropping the weak 1896 plate changes nothing.
- As a second test I slid the old record along the 2010–2026 curve. The best match is 22.7 years, with χ² 33 for 22 seasons after allowing 0.3 mag of cycle-to-cycle change. Other shifts match worse, or overlap in only about ten seasons.
- **It is not a perfect clock.** The two starts (1935–36 and 2024–25) are 4 × 22.1–22.4 years apart. The recoveries prefer about 22.7. The current drop is also shallower so far than 1936 (0.7 against 1.1 mag).
- **Chance.** Random on/off histories, sampled at the same dates and with at least as many changes, allow some period between 15 and 40 years in 2% of cases. If the spells are fairly regular in length but not tied to a clock, the figure is 13%. So the repeated fading is firm, and a strict period is likely but not proven.

The start and end near 1958, 1970, 1980 and 1993 were not observed. The period is an inference across those gaps.

## A companion's disc, or the star's own dust?

**No colour change, now over a wider range.**
- Gaia: d(BP−RP)/dG = −0.018 ± 0.003, or −0.009 ± 0.010 if 0.05 mag of real colour jitter is allowed.
- Gaia epoch spectra: the faint-to-bright ratio is flat from 330 to 1050 nm to a few per cent, with no emission line appearing.
- WISE: I refitted 23 epochs of time-resolved unWISE images from 2010 to 2024. The two bands follow the Gaia curve once a constant glow from dust is removed. The star's own W1−W2 comes out at 0.04 ± 0.06, as for a bare giant. The same share of starlight is hidden at 4.6 µm as in visible light.
- The blocking material is therefore opaque clumps or grains larger than several micrometres.

**The dust that glows does not fade with the star.** It is near 450 K if treated as one temperature, emits about 8% of the star's light, and sits near 2.4 au. We see it whether or not the star is hidden.

**A companion's disc does not fit the timing.** The star is faint for roughly 55 to 60% of the cycle. A disc of 0.4 times the orbit's size, near the largest a companion can hold, would hide the star for at most 2.9 of the 22.5 years, on a circular or an eccentric orbit. ε Aurigae (about 2 years in 27) and TYC 2505-672-1 (about 3.5 in 69) do fit that picture. This star does not.

**The star's own disc does.** If a tilted or warped disc surrounds the star, or a binary that contains it, the star can spend about half of each cycle behind the disc's edge. KH 15D and the RVb stars work this way. For a total mass of 1.2 to 3 solar masses, a 22.5-year orbit has a semi-major axis of 8 to 11 au. A slowly turning warp in the inner disc is an alternative that needs no wide companion.

**Edge speed.** If a sharp opaque edge had crossed the star in 1935–36, it moved at more than about 0.4 km/s. The 2015–2018 recovery took years, while a sharp edge at orbital speed would take weeks. The edge is therefore ragged or graded, or it moves slowly.

**No direct sign of a companion.** Gaia DR4 epoch astrometry (70 transits) fits a single star, with no acceleration above about 0.04 mas/yr². A 22-year orbit at this distance could give up to about 0.07, so this limit is weak. A formal signal near 1 year is probably an artefact of the yearly parallax cycle.

## What to expect

If the 1930s repeat, the star falls again to 1.7 mag or more below normal between early 2027 and early 2028, stays faint into the 2030s, and recovers around 2038 to 2039. Staying within 0.8 mag of normal through 2028, or returning to normal before 2030, would count against this. It is G about 15.9 now, so a spectrum is easy.

## Changes to the parent finding

- "Bright in 2000" needs a small change. With modern colours for calibration, 2MASS has the star 0.34 ± 0.02 (J), 0.31 ± 0.04 (H) and 0.24 ± 0.04 (K) mag below normal.
- "Has stayed bright since" 2019 held only until late 2024.
- "Dim since 2010" is confirmed with the full WISE series, and DECam has it 1.89 mag down in March 2013 and 2.77 in January 2014 (the second near a detector edge).
- The dips in SkyMapper g and r in 2020 and 2021 look real: 0.1 to 0.3 mag, slightly deeper in the blue.

## Confidence (judgment, not computed)

- The star faded in 1935–36: 97%. It is fading again since late 2024: 98%.
- The fadings follow a cycle near 22–23 years: 85%.
- Dust around the star itself, or around a binary containing it: 80%. A separate companion's disc in transit: 5%. Something else: 15%.

## Limits

- The period search and the 0.6 mag divide were set up after I had seen the light curve. The random-history test is the check on that.
- The plates are blue and the modern data mostly red. This matters little while the fading is colourless.
- Harvard B plates reach the star only barely when it is faint, so depths for 1939–1946 are rough. Two 1943–1945 seasons scatter by 0.4 to 0.6 mag.
- ATLAS depths use a normal flux computed from SkyMapper, good to about 10%.
- The radial velocity in Gaia (−92 ± 13 km/s) rests on a spectrum of very low signal and says nothing about an orbit.
- Not obtained: blue sky-survey plates, the NOIRLab catalogue, OGLE photometry (not public here). VVV does not cover the star. TESS pixels blend it with brighter stars.

## Most useful next steps

1. A spectrum now and another when the star is deeper. This would show a post-giant star, gas emission, or an ordinary giant.
2. Radial velocities over a few years.
3. Plates from 1955 to 1995 in other archives. A start is expected near 1958 and 1980, and a recovery near 1970 and 1993.
