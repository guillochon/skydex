---
parent: gaia-dr4-unlisted-transients
id: catalogue-row-is-at-2016jjs
title: "One uncounted catalogue row is the known transient AT 2016jjs"
kind: follow-up
author: "James Guillochon (@guillochon)"
date: "2026-12-24"
summary: "Gaia DR4 3731310498336966272, one of the rows left uncounted because the Transient Name Server was not reached, is AT 2016jjs (0.34″). The entry's count of 163 is not affected."
evidence:
  - label: "Catalogue row"
    value: "Gaia DR4 3731310498336966272, tier B, counted = no"
  - label: "Known transient"
    value: "AT 2016jjs, reported by Galaxy Zoo, 2016-03-01, magnitude 19.6"
  - label: "Separation"
    value: "0.34″"
  - label: "Gaia dates"
    value: "2016-02-05 to 2016-05-22, peak G = 19.16"
---

## Findings

- The row for Gaia DR4 3731310498336966272 in `catalog.csv` says the Transient Name Server was not reached. The source is [AT 2016jjs](https://www.wis-tns.org/object/2016jjs), 0.34″ away.
- The times match. Gaia saw the source from 2016-02-05 to 2016-05-22, and the discovery date of AT 2016jjs is 2016-03-01.
- The redshift listed with AT 2016jjs (0.0235) agrees with the entry's value for the host, ECO 8658 (0.0233).
- The entry already excludes this row from its 163, so no claim changes. The row could now carry the name.
- No other row of `catalog.csv` matched a catalogued transient within 5″ in this check. The Open Astronomy Catalog is incomplete, so the remaining "not reached" rows still need a direct search of the Transient Name Server.

Found while cross-matching Skydex positions with the Open Astronomy Catalog (snapshot ending April 2022). Claude did the analysis and drafting.
