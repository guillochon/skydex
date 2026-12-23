# Optical source of 2020 and remeasured radio data for RACS/VLASS J135259.29-214135.4

Python 3 with numpy, scipy, astropy, photutils, requests, pandas, matplotlib, pillow and pyvo.
`WORKDIR` is any folder for downloads (about 1 GB). Nothing there is committed.

| Script | Does | Writes |
|---|---|---|
| `decam_diff.py WORKDIR` | Fetches every public DECam exposure (one CCD each) and the Legacy DR10 catalogue; difference photometry | `decam_diff.csv` |
| `vlass.py WORKDIR` | VLASS Quick Look fits, field flux scale, ties to the optical frame | `vlass_flux.csv`, `vlass_field.csv`, `vlass_ties.csv`, `vlass_results.json` |
| `decam_position.py WORKDIR` | Position of the 2020-02-10 source in the Gaia frame | `decam_position.json` |
| `event_checks.py WORKDIR` | Elongation against injected sources; known asteroids (SkyBoT) | `event_checks.json` |
| `ztf_diff.py WORKDIR`, then `ztf_seasons.py WORKDIR` | ZTF difference photometry up to April 2023; season stacks with sky and galaxy controls | `ztf_diff.csv`, `ztf_seasons.csv` |
| `ztf_excess.py WORKDIR` | March-July 2020 stack minus the other seasons, with the same at sky positions | `ztf_excess.json` |
| `atlas_limits.py WORKDIR` | ATLAS 20-day stacks, controls, gaps, injected flares | `atlas_bins.csv`, `atlas_limits.json` |
| `vst_u.py WORKDIR` | VST-ATLAS u image of 2020-01-28 minus 2021 DECam u | `vst_u.txt` |
| `askap_catalogues.py` | RACS catalogue entries, field slopes, list of newer ASKAP images | `racs_catalogue.csv`, `racs_slopes.json`, `askap_unmeasured.csv` |
| `host.py WORKDIR` | Chance alignment and luminosities | `host.json` |
| `figure.py WORKDIR OUT.webp` | The figure | |

Two inputs are fetched by hand:

- ATLAS: request forced photometry (difference images, MJD from 57200) at the positions in `atlas_limits.py` from
  fallingstar-data.com and save the tables as `WORKDIR/atlas/<name>.txt`.
- VST: the ATLAS survey u tile observed 2020-01-28T08:47:29.843, from the ESO archive, into `WORKDIR/vst/`.

Notes

- DECam: the archive's `hdu_idx` is one lower than the index its download service needs; the script checks each file's WCS.
  The 2020-02-10 image is never used in a reference.
- DECam rows without a flux had too few usable stars or no reference in the band (u and Y).
- ATLAS baselines step at MJD 58417 and 58882, when the reference image changed. Each phase has its own baseline.
  Without this, false flares appear.
- ZTF `flux_mirror` is the same fit at the point mirrored through the galaxy centre; it is only 2.7 arcsec away and shares light with the target.
