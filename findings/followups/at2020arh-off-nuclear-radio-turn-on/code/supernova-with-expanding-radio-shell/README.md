# AT 2020arh: single-date radio spectrum, expansion model and supernova templates

Python 3.12 or later with numpy, scipy, astropy, pandas, requests, matplotlib, pillow, sncosmo, iminuit and emcee.
Make a work folder with the subfolders `raw`, `vl`, `ztf`, `ls` and `casda` and a `scripts` folder holding these
scripts (about 250 MB in use). Copy `radio_photometry.csv` from the entry's code folder into the work folder.
Run each script from the work folder, for example `python scripts/vl_an.py`.

| Step | Script | Does |
|---|---|---|
| 1 | `web.py`, `vget.py`, `zget.py` | Downloads: SDSS, ZTF image list and WISE (IRSA), VLASS cutouts (CADC), ZTF difference-image cutouts |
| 2 | `vl_an.py` | VLASS fluxes, 1,500 blank positions, field flux scale, slope inside 2-4 GHz (`vlass.csv`) |
| 3 | `inband.py` | Slopes of field sources against RACS-mid (`inband_controls.csv`). Needs `casda/mid.csv`: all rows of `AS110.racs_mid_components_v01` within 0.5 deg, from the CASDA TAP service |
| 4 | `astrom.py` | VLASS positions against Legacy Surveys DR10 for field sources |
| 5 | `ssa.py`, `joint.py` | Radius and speed at the two VLASS dates; joint fit of all radio data with the launch date free (`joint.json`) |
| 6 | `zph.py` | ZTF difference photometry, blank positions, position of the transient (`ztf_diff.csv`) |
| 6b | `zlate.py`, `zph_all.py`, `seasons.py` | The same photometry on the deepest images of each later season (`ztf_seasons.csv`; seasons start in late May) |
| 7 | `sn.py`, `sn2.py` | Colours, blackbody temperatures, supernova templates (`template_fits.csv`) |
| 8 | `wctl.py` | WISE epochs against field stars |
| 9 | `figure.py` | The figure |

Notes

- `joint.json`: `free` and `fixed` hold the 2.5, 16, 50, 84 and 97.5 percentiles (rows) of launch year, m (R grows as time^m),
  a (peak frequency falls as time^-a), peak frequency in GHz and peak flux density in mJy on 2024-06-28, and electron index p.
  `z` holds radius (cm), field (G), energy (erg) and mean speed (c) for five redshifts, with the launch fixed at the optical transient.
- Priors: launch uniform from 2016.0 to 2021.7, m uniform from 0.4 to 1.0, p uniform from 2.1 to 3.3.
- Radii use Chevalier (1998, ApJ 499, 810) with energy fractions of 0.1 in electrons and in the magnetic field.
- Two ZTF g points (MJD 58872.15 and 58875.13) are alert magnitudes from ALeRCE; IRSA did not serve those images to us.
