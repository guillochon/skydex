---
parent: ztf-dr24-galactic-plane-344m-bh-microlensing-binaries
id: five-events-are-gaia-alerts
title: "Four of the five new microlensing events were public Gaia alerts in 2021"
kind: correction
author: "James Guillochon (@guillochon)"
date: "2026-12-24"
summary: "The entry reports zero Gaia Alerts matches for its six microlensing events. Five are in the alert list within 0.25″, including four of the five marked new. Gaia called three of those four candidate microlensing events in 2021."
evidence:
  - label: "Data checked"
    value: "Entry positions against the full Gaia Science Alerts list (alerts through 2025-01-15), 3″ radius"
  - label: "Matches"
    value: "5 of 6 events, at 0.03–0.21″"
  - label: "Marked new, but alerted in 2021"
    value: "ZTF21acnfrae, ZTF21aapwdxb, ZTF21abhqzzh, ZTF21abouknq"
  - label: "Still without a Gaia alert"
    value: "ZTF24abydjdi / AT 2024aifw, which peaked after the alert list ends"
---

## What needs correcting

The entry says all six events have zero Gaia Alerts matches, and marks five as new. Five of the six are in the [Gaia Science Alerts list](http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv):

| Entry name | Entry status | Gaia alert | TNS name | Separation | Alert date | Gaia's comment |
|---|---|---|---|---:|---|---|
| ZTF21acnfrae | New | [Gaia21fkl](http://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia21fkl/) | [AT 2021agcl](https://www.wis-tns.org/object/2021agcl) | 0.03″ | 2021-12-03 | "candidate microlensing event" |
| ZTF21aapwdxb | New | [Gaia21bfr](http://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia21bfr/) | [AT 2021fbo](https://www.wis-tns.org/object/2021fbo) | 0.13″ | 2021-03-05 | "candidate microlensing event" |
| ZTF21abhqzzh | New | [Gaia21ecz](http://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia21ecz/) | [AT 2021xyx](https://www.wis-tns.org/object/2021xyx) | 0.21″ | 2021-09-03 | "candidate microlensing event" |
| ZTF21abouknq | New (Tier-2) | [Gaia21eeb](http://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia21eeb/) | [AT 2021ygw](https://www.wis-tns.org/object/2021ygw) | 0.04″ | 2021-09-06 | brightened by 0.8 mag in 1 year |
| ZTF22aamzzsp | OGLE validation | [Gaia22duy](http://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia22duy/) | [AT 2022tvf](https://www.wis-tns.org/object/2022tvf) | 0.03″ | 2022-09-09 | "candidate microlensing event" |

The dates fit too. The entry's peak times for the four "new" events run from the day of the alert to about 4 months after it. They are the same events.

## What still stands

- The entry's ZTF fits, timescales and parallax estimates are not affected. This check did not redo them.
- For ZTF21abouknq, Gaia reported the brightening but did not suggest microlensing, so that classification may still be new.
- ZTF24abydjdi has no alert in the list. The list ends in January 2025 and the entry puts the peak in May 2025, so this is not evidence that it was unreported.

## Suggested change

Credit the Gaia alerts, remove "zero Gaia Alerts", and describe the first three as known candidates with new ZTF modelling. It would also be worth finding out why the entry's own check of the Gaia alerts returned nothing, because the same check was used for its other targets.

Found while cross-matching Skydex positions with the Open Astronomy Catalog (snapshot ending April 2022). Claude did the analysis and drafting.
