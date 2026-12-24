# Code and tables

`python3 check.py` recomputes the main numbers from the tables here. It needs Python 3 and numpy.

| File | Contents |
|---|---|
| `lightcurve.csv` | Flux of DGB01-001 in nanomaggies (AB zero point 22.5), not corrected for dust. VST and Gaia rows are copied from the original finding. |
| `spherex_galaxy_spectrum.csv` | SPHEREx spectrum of the neighbour galaxy, 0.75 to 5 microns |
| `redshift_scan.csv` | Chi-squared against redshift for the galaxy templates |
| `mosfit_results.csv` | Results of every finished MOSFiT run, with 16, 50 and 84 percent points of each parameter |

The scripts in `method/` record how the measurements were made. They need the public images and are not set up to run on their own.

| Script | Purpose |
|---|---|
| `dia.py` | Image subtraction, matched point-spread functions, control positions, test stars |
| `run_decam.py`, `run_ps1.py` | Subtraction for each DECam and Pan-STARRS image |
| `late.py` | Tests of the late residuals with galaxies of similar brightness |
| `specz.py` | Galaxy redshift |
| `bbfit.py`, `evol.py` | Black-body fits and expansion |
| `models.py`, `mosmodel.py`, `fit.py` | MOSFiT 2.1.1 models and priors, sampled with dynesty |

`models.py` changes one thing in MOSFiT. The interaction model stops its power on a coarse time grid, which can be wrong by days. The script adds grid points on both sides of each stop.

In `mosfit_results.csv`, masses are in solar masses, speeds in km/s, spin period in ms, magnetic field in 1e14 G, temperature in K, `r0` in AU, `rho` in g/cm3 and `t0` in MJD. `lnsys` is the log of the fractional model error.
