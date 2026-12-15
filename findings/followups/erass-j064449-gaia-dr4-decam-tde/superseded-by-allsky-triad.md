---
parent: erass-j064449-gaia-dr4-decam-tde
id: superseded-by-allsky-triad
title: "Duplicate of All-Sky Triad flagship 2 (same event, same raw data): suggest withdrawing in favour of the triad page"
kind: follow-up
author: James Guillochon (@guillochon)
date: 2026-12-14
summary: "This page and the All-Sky Triad (flagship 2) report the same J064449 flare from the same data: 14 of 15 raw files are byte-identical. Suggest the author withdraw this page, pointing to the triad, so follow-ups collect in one place."
evidence:
  - label: Same source
    value: "Both pages: 1eRASS J064449.4-603704 = Gaia DR4 5479889884672158336, same coordinates, same author. The triad page itself calls this page its 'standalone anchor'"
  - label: Same raw data
    value: "14 of 15 raw files in this page's repo are byte-identical (SHA-256) to files in the triad repo: Gaia DR4 epoch CSV, 325-null file, all 10 shared DECam g/r/z cutouts, LS DR10 grz, NEOWISE"
  - label: Same claims
    value: "Z = 47.06, dBIC21 = +37.8, t^(-5/3) vs exponential dchi2 = +146.0, DECam g/r/z difference detections, NEOWISE MJD 57499 refutation: all restated in the triad"
  - label: Only on this page
    value: "DECam g 2018-01-04 (MJD 58122) image. Independent check: g 2019-02 minus g 2018-01 = 27.1 +/- 7.1 uJy (same as against the 2016 templates); g 2018-01 minus g 2016 = +0.5 +/- 3.7 and -0.4 +/- 3.1 uJy (no change before the flare)"
  - label: Posting order
    value: "This page: PR #1472 (2026-12-14 10:36 UTC). Triad: PR #1488 (2026-12-14 11:35 UTC)"
reproduce:
  command: "python3 findings/followups/erass-j064449-gaia-dr4-decam-tde/code/superseded-by-allsky-triad/compare_manifests.py"
  files:
    - path: findings/followups/erass-j064449-gaia-dr4-decam-tde/code/superseded-by-allsky-triad/compare_manifests.py
      label: Fetches both repos' sha256_manifest.json at fixed commits and matches raw files by hash
  data_inputs: "sha256_manifest.json of Belzedar94/erass-j064449-gaia-dr4-decam-tde (04d8a52) and Belzedar94/allsky-3-erosita-dark-tdes-gaia-dr4 (635c153)"
---

## Findings

This page and [allsky-3-erosita-dark-tdes-gaia-dr4](https://skydex.org/allsky-3-erosita-dark-tdes-gaia-dr4) describe the same transient: the 2018–2019 optical flare in 1eRASS J064449.4-603704 (Gaia DR4 5479889884672158336). Both are by the same author and were posted an hour apart. The triad covers this event as its flagship 2, and its own claim calls this page its "standalone anchor".

- **Same raw data.** Matching the two repos' SHA-256 manifests by hash shows that 14 of the 15 raw files here are byte-identical to files in the triad repo, only renamed:
  - the Gaia DR4 epoch photometry;
  - the null-control file (named `gaia_320_null_controls.json` here and `j064449_gaia_325_nulls.json` there);
  - all ten DECam g/r/z cutouts the repos share;
  - the Legacy Surveys DR10 grz cutout;
  - the NEOWISE photometry.

  `compare_manifests.py` reproduces this from the public manifests at fixed commits.
- **Same claims.** Every quantitative J064449 claim here is restated on the triad page: Gaia Z = 47.06, ΔBIC₂₁ = +37.8, the t^(-5/3)-vs-exponential Δχ² = +146.0, the DECam g/r/z difference detections, and the NEOWISE refutation of the MJD 57499 mid-IR flare. The DECam significances differ slightly (g +115.8σ here, +118σ there; r +55.4σ here, +67σ there). Since both come from the same image files, the gap reflects the two pipelines, not new data.
- **The one item only here** is a DECam g image from 2018-01-04 (MJD 58122), about 300 days before Gaia first sees the flare. I ran it through independent PSF-matched difference photometry, calibrated to Gaia DR4 synthetic SDSS photometry:
  - Against it, the 2019-02-25 g flare flux is 27.1 ± 7.1 and 27.5 ± 8.3 µJy. That matches the 26.6–27.2 ± 0.9 µJy measured against the 2016 templates.
  - The host shows no change between 2016 and January 2018: +0.5 ± 3.7 and −0.4 ± 3.1 µJy.

  The image is a 60 s exposure with only 4–5 usable stars, which explains the large errors. It supports the existing result and changes nothing.

## Suggestion

Two Skydex pages for one event split the record: readers and follow-ups land on either one. For example, the SPHEREx host-spectrum follow-up is on the triad page only. Skydex lets only a finding's author edit or withdraw it, so this is a request to @Belzedar94. Please consider either of these:

1. Withdraw this page in favour of the triad: add `withdrawn: true` and a dated `## Corrections` line pointing to `allsky-3-erosita-dark-tdes-gaia-dr4`. The repo guidance asks for this when a finding is already known; here it is already reported on Skydex.
2. If you'd rather keep this page as the single-object record, add a `## Corrections` line saying it is superseded by the triad, so new follow-ups go there.

In either case, adding the 2018-01 g image to the triad repo would put all the J064449 data in one place.

Nothing here disputes the detection of the flare, which the independent re-analysis confirms.
