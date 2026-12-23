# Two-phase class fit for MACS J0416 System 6

Python 3.12 with numpy, scipy, astropy, astroquery, photutils, sncosmo, extinction, pandas, matplotlib, fsspec, aiohttp, pillow. Run in a scratch copy of this folder. No large downloads: cutouts are read by HTTP range from the public STScI bucket.

1. `list_visits.py` (saved to `ir_visits.csv`; `hst_ir_visits.csv` is the same list without URLs), `cut_jwst.py`, `cut_hst.py`: visits and cutouts.
2. `run_jwst.py`, then `run_hst.py f105w` (also f125w, f160w, f140w): forced photometry at A, B and C. `run_jwst.py` reads aperture corrections from the parent finding. `inject.py` adds 60 nJy sources at C. Join the four `hst_phot_<band>.csv` files into `hst_phot.csv`.
3. `lib.py`: builds 121 light-curve tables. `gfit.py`: evidence for each one. `variants.py 0 1` and `freedelay.py 0 1`: other assumptions, and a free delay. `summarize.py`: tables by class.
4. `recover.py 0 1`: 32 simulated events, each fitted without its own template. `forecast.py`: third image and later dates. `figmain.py`: the figure.

`fit.py` holds the data vector, class luminosity priors and simulator. Its own Monte Carlo evidence was too noisy and is not used; `gfit.py` replaced it.

Tables: `class_evidence.csv` is ln evidence relative to Type II. `free_delay.csv` has rows of B-minus-A delay in days. `forecast.csv` is median and 68% range in nJy. In it, `MB` is meaningless for TDE, and `lnBF_C` compares each class prediction at C with no signal.
