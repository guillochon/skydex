# Code and data for the follow-up on three southern white dwarfs

A = Gaia DR4 6497287883844626688, B = 6447828827171364224, C = 6570318580033117312. Magnitudes are "fainter by", so positive means a fade. Raw images and full light curves are not included; every script says what it reads and writes.

`python make_figure.py` redraws the figure from the tables here.

## Tables

- `summary.json`: every number quoted in the follow-up.
- `epochs_A.csv`, `epochs_C.csv`: Gaia, SkyMapper and DECam brightness, with the comparison stars of each frame.
- `atlas_60d.csv`, `atlas_nights.csv`: ATLAS averages for stars, comparison stars (`comp`) and blank positions beside the bright neighbour (`ring`).
- `atlas_results.json`, `atlas_injections.csv`: dip search, and artificial dips recovered.
- `sm_star.csv`, `dc_star.csv`: every SkyMapper and DECam measurement of the three stars, including poor frames.
- `bring.csv`: false signal at blank positions around star B's neighbour in DECam.
- `a_gaia_fast.json`, `b_dips.json`, `recurrence.json`, `c_slow.json`, `c_detrended.json`, `c_gaia_period.json`, `c_colour.json`, `plates.json`, `tess_limits.json`, `tess_inject_raw.json`: results of the scripts below.

## Scripts

- Positions and controls: `getgaia.py`, `atlas_targets.py`.
- ATLAS: `atlas_submit.py` (needs your own token), `atlas_analyze.py`, `atlas_inject.py`, `cslow.py`.
- SkyMapper: `smget.py`, `smphot.py`, `smcal.py`. DECam: `nlfind1.py`, `nlhdu.py`, `dcall.py`, `dcphot.py`, `dccal.py`, `bring.py`, `a2021.py`. Both use `relcal.py`.
- TESS: `tessget.py`, `tessred.py`, `tesslim.py`, `tessinj.py`.
- Star A: `a_gaia_fast.py`, `recur.py`. Star B: `b_gaia_dips.py`. Star C: `c_detr.py`, `c_gaia_per.py`, `c_colour.py`.
- Plates: `plget.py`, `plate.py`, `plate2.py`.
- `assemble.py`, `collect.py`, `make_figure.py`: tables, summary and figure.

## Method

Each star and its Gaia neighbours are fitted together at fixed Gaia positions with a Moffat profile measured in the same frame. Frames are put on one scale with field stars; the error includes the frame's zero point. "Normal" for star A is its level before 9 January 2018; for star B, outside July to November 2018; for star C, its average.

ATLAS difference fluxes are zeroed per telescope and filter, averaged by night, and searched in windows of 1 to 120 days. Artificial dips are added to single exposures before zeroing. A dip counts as recovered if an overlapping window is deeper than any seen in the star itself or its controls.

Gaia DR4 epoch photometry (`gaiaep_*.csv`) comes from the Gaia archive (table and columns as in the parent entry).
