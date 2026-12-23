# Timing, LBT and pulsation test

`check.py` needs only Python 3 and numpy. It reads `hst_lightcurve.csv` and repeats the fade limit and the pulsation fits in a few seconds.

The other scripts record how the measurements were made. They need astropy, scipy, photutils and fsspec, public HST, LBT and Spitzer files in local folders, and (for LBT) Gaia and PS1 tables. They are analysis records, not a one-command pipeline.

- `hst_cutouts.py`: byte-range cutouts of the drizzled HST images from the public MAST bucket.
- `hst_aperture.py`, `hst_psf.py`, `hst_ensemble.py`: alignment, two photometry methods, control positions and comparison stars. Run in that order.
- `f160w_controls.py`, `f160w_calibration.py`: the F160W control test along the diffraction spikes.
- `luminosity.py`: blackbody fits and the expected infrared flux of a dusty survivor.
- `lbt_astrometry.py`, `lbt_forced.py`, `lbt_mirror.py`: two attempts on the LBT frames.
- `spitzer_pairs.py`: differences of IRAC pairs.
- `archive_checks.csv`: what each archive holds.

In `hst_lightcurve.csv`, `ap_` columns are ensemble-calibrated apertures (r = 3 pixels) and `psf_` columns are PSF fits. Fluxes are in nJy. Encircled-energy factors are approximate, so absolute fluxes carry a further 5 to 10 percent uncertainty. The 2023 PSF fluxes have not had the control offset of -3 nJy removed; `check.py` does that.
