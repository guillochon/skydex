# ATLAS forced photometry of HSC 44261340, 2015–2026

Use Python 3.12+ with numpy, pandas, requests, matplotlib and pillow.

| Step | Script | Writes |
|---|---|---|
| 1 | `atlas_submit.py`: queues forced photometry on the ATLAS server (fallingstar-data.com) at the star and six control positions 10–11″ away, from MJD 57000, and downloads each light curve. Needs an ATLAS API token in `ATLAS_TOKEN`. | `lc/*.csv` (not committed, about 4,900 rows each) |
| 2 | `atlas_analyze.py`: cleans each light curve, stacks per night and per season, and derives the limits at the star | `atlas_results.json`, `star_nights.csv` |
| 3 | `atlas_figure.py`: season means for the star and the controls | `atlas.webp` |

**Cleaning.** We keep measurements with no error flag (`err = 0`), 0 < `duJy` < 120, `chi/N` < 5 and a 5σ limit fainter than 17.5 mag. That keeps about 94% of measurements at every position.

**Stacking.** Measurements from one night and filter are combined by inverse-variance weighting. Seasons run from October to September and are named by their starting year. Season errors are scaled up by √(χ²/ν) where that exceeds 1. Seasons with fewer than five nights are left out of the limits.

**Limits.** The nightly outburst limit is five times the median nightly error. The re-brightening limit is three times the smallest season error, a change relative to the star's own 2015–2026 mean. ATLAS fluxes are differences from the ATLAS reference images, so the absolute level at any position carries an offset of a few μJy from the reference. The six control positions measure that offset.
