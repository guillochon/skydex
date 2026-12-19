# DECam 2014–2025 and early Hubble checks for HSC 44261340

Use Python 3.12+ with numpy, scipy, astropy, astroquery, photutils, requests, pandas, psutil, matplotlib and pillow. Raw data are downloaded by the scripts and not committed.

## `decam/`

Run from inside `decam/`, in this order:

| Step | Script | Writes |
|---|---|---|
| 1 | `find_ccd.py`: reads each exposure's headers from the NOIRLab header API and finds the CCD holding the star | `ccd_hits.csv` |
| 2 | `get_ccds.py`: downloads that one CCD (image, data-quality mask, weight map) per exposure | `ccd/` |
| 3 | `decam_prep.py ccd/*_ooi_*.fits`: 400 × 400 px stamp, bad pixels masked, TAN WCS refitted to Gaia DR3 | `prep/` |
| 4 | `scene_fit.py $(cat fit_list.txt)`: scene-model photometry, one processing version per exposure | `scene_fit_results.jsonl`, `stamps/` |
| 5 | `combine.py`: frame cuts, local-offset correction, season means | `decam_results.json` |
| 6 | `summary_figure.py` | `decam.webp` |

`decam_files.csv` lists the 156 public DECam instcal exposures near the star (image, dqmask and wtmap rows) from the NOIRLab Astro Data Archive.

Steps 3 and 4 read files from the sibling `archive-sweep-2004-2013/eso/` folder: `gaia_dr3_15arcmin.csv` (from `gaia_get.py`), the 2003 ACS images (from `hst_get.sh`) and `hst2003_catalog_13arcsec.csv`.

**Method.** `scene_fit.py` is the ESO scene fit from the archive sweep, extended with DECam filter wavelengths. The model is the 2003 ACS image interpolated to the DECam band (z and Y also use the 2004 ISAAC J magnitude), smoothed with a fitted Moffat PSF, plus a tilted plane and a free point source at the star. Since the model holds the star at its 2003 brightness, the free term is the change since 2003. Field stars from the 2003 catalogue set the flux calibration of each frame. Errors are the scatter of the same fit at about 250 random positions. `combine.py` subtracts each frame's median result at positions 0.8–4″ from the star, because a free point source fits slightly negative everywhere in this crowded disk.

## `hubble_pre2001/`

- `footprints.py` reads `ehst_pre2001_6arcmin.ecsv`, the ESA eHST ObsCore table of all Hubble observations within 6′ of the star up to 2001-04-27 (a 6′ cone search on the eHST TAP service; not committed, 0.5 MB). It prints which footprints contain the star and how far the rest miss: `coverage.txt`.
- `check_frames.py` reads the two GO 5446 WFPC2 c0m files (u29r1i01t, u29r1i02t, from MAST) and the four GO 8816 drizzled UV products (from eHST). It prints where the star falls relative to each 1994 chip and the 2001 header keywords and pixel statistics: `check_frames.txt`.
