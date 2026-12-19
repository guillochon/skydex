# Archive sweep of HSC 44261340, 2004–2013

Each folder handles one archive. The scripts download their own data (several GB in all; none committed) into the folder they run from, and write the result files committed here. Use Python 3.12+ with numpy, scipy, astropy, astroquery, pyvo, photutils, reproject, scikit-image, requests, pandas and matplotlib.

| Folder | Archive | Order to run | Results |
|---|---|---|---|
| `eso/` | ESO raw frames (FORS1/2, WFI and header checks for every in-window instrument) | `query_tap.py`, `list_window.py`, `fetch_headers.py`, `header_coverage.py`, `download.py`, `gaia_get.py`, `hst_get.sh`, `hst_catalog.py`, `fors2_prep.py`, `wfi_check.py`, `run_all_fits.py` (calls `scene_fit.py`), `combine.py`, `build_results.py`, `make_figure.py` | `eso_results.json`, `eso_photometry_by_dataset.json`, `header_coverage.csv` |
| `uv/` | GALEX visits (MAST) | `q2.py`, `download.py`, `photometry.py`, `uv_other.py`, `make_figure.py` | `results.json`, `visits.csv`, `uv_other.txt` |
| `uv/swift_uvot/` | Swift UVOT (HEASARC) | `list_uvlog.py`, `download_heasarc.py`, `uvot_phot.py` | `uvot_results.json` |
| `uv/z0mgs/` | z0MGS GALEX maps (IRSA) | `download_z0mgs.py`, `z0mgs_check.py` | `z0mgs_results.json` |
| `noirlab/` | NOIRLab Astro Data Archive (CTIO 0.9 m, 4 m Mosaic-2, NEWFIRM) | `download.py`, `get_cats.py`, `reduce_optical.py`, `reduce_optical_retry.py`, `optical_diff.py` (uses `diffphot.py`), `reduce_newfirm.py`, `newfirm_diff.py`, `compile_results.py`, `make_figure.py` | `noirlab_results.json`, `optical_results.csv` |
| `wise_spitzer/` | WISE/NEOWISE single exposures, Spitzer MIPS and IRS (IRSA) | `wise_epochs.py`, `wise_frames_tap.py`, `wise_frames_cover.py`, `dl_wise.py`, `wise_diff.py`, `wise_catalogs.py`, `spitzer_warm_check.py`, `spitzer_warm_check2.py`, `dl_spitzer.py`, `dl_spitzer2.py`, `mips24.py`, `irs_hdr.py`, `irs_slit_check.py`, `collect_results.py`, `make_figure.py` | `results_wise_spitzer.json`, `irs_slit_check.json` |

`summary_figure.py` draws the summary timeline from the committed result files alone.

## ESO method, in brief

`scene_fit.py` fits a 24″ cutout of each ground-based frame with a model built from the 2003 HST/ACS image: F435W/F555W/F814W are interpolated to the ground filter and smoothed with a fitted Moffat PSF, plus a tilted plane and a free point source at the star. Because the model already contains the star at its 2003 brightness, the free term measures the change since 2003. The flux scale comes from HST, so no separate photometric calibration is needed.

Errors are empirical: the same fit is repeated at about 250 random positions and about 80 positions 0.8–4″ from the star. A free point source fits slightly negative everywhere in this crowded patch, so the median of the nearby test positions is subtracted as a bias. Frames are bias and overscan subtracted but not flat-fielded. Filters that contain strong nebular lines are flagged as unreliable, because the HST continuum model has no line emission.
