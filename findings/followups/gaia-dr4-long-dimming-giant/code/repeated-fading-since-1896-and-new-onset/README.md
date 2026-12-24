# Files

"Fainter" is always magnitudes below the star's normal light (Gaia G 15.18 in 2019). Years are decimal.

| File | What it holds |
|---|---|
| `period.py` | Period test. Reads `epochs.csv`, writes `seasons.csv`. Optional argument: the magnitude that divides bright from faint |
| `template.py` | Slides the old record along the 2010-2026 curve; geometry numbers. Reads `seasons.csv` |
| `fig.py` | Draws the figure. Argument: period in years |
| `collect.py` | Combines all the tables below into `epochs.csv` |
| `plates_all_phot.csv` | One row per DASCH plate: `flux`, `eflux`, `snr`, `fainter`; `nbr` = residual of a constant star of G 15.86 on the same plate; `e0`...`e30` = flux expected if the target were 0...3 mag below normal; `sdf` = scatter of field stars |
| `plget.py`, `plphot.py`, `plrun.py`, `dl4.py` | Plate cutouts from the DASCH service, scene fit, per-plate calibration |
| `atlas_seasons.csv`, `atan.py` | ATLAS difference flux (microjansky) by quarter, relative to 2023.0-2024.6, for target, neighbour (`nbr`), two blank points and comparison stars |
| `asassn_seasons.csv`, `asan2.py`, `asassn_controls.py` | ASAS-SN g flux by quarter. The aperture blends the target with its bright neighbour |
| `wise_epochs.csv`, `wise.py`, `unw_get.py` | W1 and W2 fluxes from a joint fit to time-resolved unWISE images |
| `wise_ctl_w1.csv`, `wise_ctl_w2.csv`, `wisectl.py` | The same fit at blank positions around the bright neighbour |
| `wise_star.csv`, `wise_star2.csv`, `phys.py` | Starlight fraction (`fstar`, `efs`) after removing constant dust glow |
| `decam.csv`, `decphot.py`; `sm.csv`, `smcal.py` | DECam and SkyMapper depths |
| `gaia_ep.csv`, `xp.py`, `astro.py` | Gaia DR4 epoch photometry; epoch-spectrum colour test; epoch-astrometry fits |

`period.py`, `template.py`, `fig.py` and `collect.py` run from the attached tables (numpy, pandas, matplotlib, Pillow).
The other scripts are the ones used on the downloaded archive data. They need those downloads and a Gaia DR3 cone table (`gaia_cone.csv`), which are not attached.
