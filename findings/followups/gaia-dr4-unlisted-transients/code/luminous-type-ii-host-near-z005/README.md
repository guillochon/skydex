# Files for the AT 2015gb follow-up

`python figure.py out.webp` redraws the figure from the tables here (needs numpy, matplotlib, Pillow).

## Tables
- `host_spectrum.csv`: SPHEREx photometry of the host galaxy, and the best galaxy models at z = 0.048 and 0.171. Rows with `used` = 0 had poor fits and were left out.
- `redshift_curves.csv`: fit quality against redshift, for the host and for the transient's Gaia spectra (free phase).
- `spherex_controls.csv`: the host method run on 11 SDSS galaxies of known redshift, with their own noise and with noise raised to the host's level per point.
- `gaia_controls.csv`: the Gaia method run on 57 Gaia supernovae with published types and redshifts (ZTF Bright Transient Survey).
- `wise_lc.csv`: WISE and NEOWISE difference fluxes. `decam_diff.csv`: DECam difference fluxes.
- `dust_fits.csv`: temperature, radius and luminosity (blackbody), and temperature and mass (thin graphite, approximate opacity), at z = 0.05. Columns give the 16, 50 and 84% points.

## Scripts
These are the working scripts, terse and lightly commented, kept as a record. They expect one working folder with the raw data, which is not committed. They need astropy, scipy, requests, psutil and GaiaXPy, and the EAZY FSPS galaxy templates.
- Host: `spx_dl`, `spx_phot2`, `hostz`. Controls: `ctlsel`, `ctl_dl`, `ctl_fit`. Transient position in SPHEREx: `spx_sn`.
- Gaia spectra: `instr`, `instr2` (instrument matrix), `tplx` (templates), `xpfit`, `xpjoint`, `xpphase` (phase limits, noise simulations), `xpwho` (single supernovae), `ha` (H-alpha). Controls: `ctl4`, `xpctl`, `ctlsum`.
- WISE: `wise_list`, `wise_dl`, `wise_phot`, `wise_diff2`, `dust`.
- DECam: `nl`, `dec_hdu`, `dec_dl2`, `dec_phot`, `dec_diff`.
