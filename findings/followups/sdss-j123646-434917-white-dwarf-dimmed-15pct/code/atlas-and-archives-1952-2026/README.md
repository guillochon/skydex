# Files for atlas-and-archives-1952-2026

`uv run --with numpy --with pandas --with matplotlib --with pillow python make_figure.py` rebuilds the figure from the tables here. The other scripts need raw data that are not attached (ATLAS light curves, survey images, plate cutouts).

## Tables

- `summary.json`, `atlas_results.json`: quoted numbers. `rel` is brightness as a fraction of normal, or the change from normal in the ATLAS files.
- `star_nights.csv`, `atlas_60d.csv`: ATLAS at the star, by night and filter, and in 60-day means (nights of the 2018 event are averaged separately).
- `atlas_injections.csv`: fraction of injected dips recovered (250 trials per row). `recovered_any_time` counts every dip; `recovered_well_sampled` counts dips observed on at least 4 nights and 15% of their days.
- `ps1_star.csv`, `ps1_critical.csv`: Pan-STARRS forced photometry of the star; the critical nights with their comparison stars. `ps1_june2011_mask_test.txt`: the two partly masked June 2011 frames.
- `bass_mzls.csv`, `ztf_new_nights.csv`, `ztf_60d.csv`: BASS/MzLS frames, ZTF images newer than the light-curve release, ZTF public light curve.
- `plate_white_dwarfs.csv`, `plate_joint.txt`, `plate_controls.json`: other white dwarfs on the POSS-I plates; the test of a common fade on both plates; field-star controls on all six plates.
- `epochs_pub.csv`: published PTF, Pan-STARRS and Gaia points, copied from the `2012-dimming` follow-up (H. Wasserbaech).
- `targets.csv`: ATLAS positions: the star, 14 comparison stars (`comp13` was still queued at the server and is not used), and three ring positions 15" from the G = 16.2 neighbour.

## Method

- **ATLAS** (`atlas_targets.py`, `atlas_submit.py`, `atlas_analyze.py`, `atlas_inject.py`): difference-image fluxes. Kept: `err = 0`, `duJy < 60`, `chi/N < 4`, 5-sigma limit fainter than 17.8. The zero level is set per filter and per reference period (the references changed near MJD 58417 and 58882), leaving out the 2018 event. Windows of 20 to 120 days with at least 4 night-filter points slide over the data. The detection threshold is the deepest window in any comparison star. Dips are injected into single exposures before the zero level is set.
- **ATLAS reduced images** (`atlas_reduced_check.py`) are not used for the star: its total flux averages about half the expected value and wanders between seasons, because of the G = 16.2 star 15" away.
- **Pan-STARRS** (`ps1_get.py`, `ps1_phot.py`, `ps1_cal.py`, `ps1_mask_test.py`, `forced.py`): PSF fits at Gaia positions on single-exposure warps, calibrated on field stars in the same frame.
- **ZTF images** (`ztf_get.py`, `ztfphot.py`) and **BASS/MzLS** (`bass_phot.py`, `bass_cal.py`): the same fit, calibrated to Pan-STARRS mean magnitudes.
- **Plates** (`plate_*.py`): 3" apertures on DSS cutouts at the proper-motion-corrected position. On the POSS-I plates the best signal within 3.4" is used, for the star and the control white dwarfs alike, because the red plate's coordinates are off by about 2.3".
