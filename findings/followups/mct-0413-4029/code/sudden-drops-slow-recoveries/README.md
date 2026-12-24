# Files

`python pop.py` reads only `saw.csv` and prints the ZTF rates by temperature.

- `saw.csv`: largest sudden drop and rise of every white dwarf in the ZTF sample (`ztfc2.py`, `ztfan.py`, `saw.py`). `inj.py`: injection test.
- `gdrop.csv`: the same search on Gaia DR4 light curves of variable hot white dwarfs (`ep.py`, `gdrop.py`).
- `events.csv`: date limits, depth and band ratios of each ZTF drop (`events.py`). `light_curves.csv`: plotted curves (`fig.py`).
- `sdss_change.csv`: PG 1526+014 between SDSS runs (`sdssan.py`). `skymapper.csv` (`sman.py`), `dc_star.csv` (`dcphot.py`, `smphot.py`, `dccal.py`, `relcal.py`).
- `mct_asassn.csv` (`asn.py`, `asan.py`, `asan2.py`), `tess.csv` (`tessred.py`), `specan.py` (SDSS, BOSS and DESI spectra from SPARCL).

Magnitudes are "fainter by". Only `pop.py` runs from this folder alone. The other scripts are given as run and need downloaded data. `wdvar.csv` is the Gentile Fusillo et al. (2021) table (Teff above 18,000 K, G 13-17.6) joined to the Gaia DR3 variable flag.
