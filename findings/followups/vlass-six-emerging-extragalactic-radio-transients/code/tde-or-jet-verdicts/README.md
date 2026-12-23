# Code for "tde-or-jet-verdicts"

Python 3 with numpy, scipy, pandas, astropy, pyvo, requests, matplotlib and Pillow; ppxf and sparclclient for the spectra.

These are the working scripts, lightly tidied. Keep them in `scripts/` inside an empty work folder and run them from that folder. They write to `raw/`, `wise/`, `zcut/` and `img/`, which you may need to create. Some were run once per target, with the target name as an argument. They are here to show the method; the tables below hold the results.

## Order

1. `targets.py`: positions. `catalogues.py`, `racs_match.py`: archive catalogue matches.
2. `vlist.py`, `vget.py`, `vlass6.py`: VLASS images, fluxes, blank positions, field sources and in-band index.
3. `vast2.py`: VAST Extragalactic DR1 component tables from CASDA.
4. `irsa.py`, `ws3.py`, `wforced.py`: NEOWISE exposures and forced photometry with stars as controls.
5. `zcut.py`, `zimg.py`: ZTF image cutouts and photometry of J0738+3628. `ztf6.py`: ZTF catalogue light curves.
6. `atlas6.py`: bins ATLAS forced photometry, requested separately with a free account.
7. `g4b.py`: Gaia DR4 epoch photometry.
8. `erosita_fetch.py`, `erosita_counts.py`, `swift_j1346.py`: X-ray counts.
9. `spectra_fetch.py`, `sig.py`: DESI and SDSS spectra and velocity dispersion (needs E-MILES templates).
10. `echo.py`, `eqlib.py`: dust temperatures, echo energy, and radio equipartition. `eqlib.py` is the method of the AT2021yky follow-up.
11. `figure.py`: the figure.

## Tables

- `vlass_fluxes.csv`: `ql` is quick-look, `se` is single-epoch. Errors are noise only.
- `wise_forced.csv`: peak image counts from a beam-shaped fit (DN; effective Vega zero points 18.70 in W1 and 17.49 in W2, set from field stars). `change_DN` is relative to the early baseline.
- `j0738_ztf_images.csv`: change in flux from the images after 2020.9, with control galaxies.
- `j0738_gaia_epochs.csv`: time is days in Gaia's scale (BJD − 2455197.5), flux in electrons per second.
- `vast_888mhz.csv`: catalogue peaks; empty means not catalogued, with the local noise given.
- `equipartition.json`: radio sizes, energies and speeds.
