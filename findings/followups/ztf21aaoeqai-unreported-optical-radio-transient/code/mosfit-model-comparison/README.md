# MOSFiT model comparison for ZTF21aaoeqai

`python scripts/check.py` recomputes the main numbers from the tables here (numpy, scipy, astropy; a few seconds).

## Photometry (`data/phot.csv`, µJy, AB, not corrected for dust)

| Band | Source |
|---|---|
| `zg`, `zr` | PSF fits at the host position in public ZTF difference images (`ztf_diff.py`). Errors come from the scatter of the same fit at empty positions. |
| `ac`, `ao` | Nightly ATLAS difference fluxes from `radio-brightening-2026`. `phot_own.csv` swaps in my own nightly averages of the raw forced photometry (`atlas_*.py`). |
| `di`, `du` | PSF-matched DECam differences (`decam*.py`, `decam_diff.csv`). The error includes the scatter of residuals at neighboring sources. The u zero point is approximate. |

Fits use MJD 59230–59400 (121 points).

## Fits

`models.py` holds the priors and likelihood, `mosmodel.py` exposes a MOSFiT model as a function, `fit.py` runs one fit and `mosfit/jobs.json` lists all of them. MOSFiT is used as the forward model only (commit ee50597). The sampler is dynesty 3.1 with slice sampling.

- **Likelihood:** Gaussian in flux, with a fractional model error (1–50%, log-uniform). Each ATLAS band has a free zero level (priors 2 µJy in c, 3 µJy in o), marginalized exactly.
- **Shared priors:** redshift flat from 0.003 to 1.2; explosion MJD 59215–59279; host A_V exponential with scale 0.5, up to 3; Milky Way E(B−V) 0.062.
- **Other redshift priors** are applied by reweighting the flat-prior samples: volume × Schechter function × host luminosity (`host`), the same without the last factor (`hostN`), and the Legacy Surveys photometric redshift (`photoz`). They are in `summary.json` along with a wider A_V prior.
- **Shock models** are kept only where the gas is optically thick, as MOSFiT's method assumes. The evidence is corrected for the prior volume removed.
- **Kinetic energy** is 0.3 M v², for a uniform sphere with outer speed v.

To rerun: work in a copy of `mosfit/`, move the folders in `mosfit/models` so that `models/` sits in the working folder, and call `python ../scripts/run.py jobs.json 4 A_ni B_ni ...`. Then run `pool.py`, `analyze.py`, `curves.py`, `summarise.py` and `figure.py`. The complete set took about a day on four cores. `atlas_submit.py` needs an ATLAS token in the environment variable `ATLAS_TOKEN`.

## Two problems found and fixed

1. **Sampling.** A first set of fits with random-walk sampling (30 steps) disagreed between seeds by up to 13 in ln Z. Those results were discarded. All the main fits here use slice sampling with 13 slices, except two nickel fits that use 100-step random walks and agree with it. One of three wind runs still differs by about 3. The parameters quoted for the wind come from the other two, which agree with the independent check.
2. **Shock end times.** In MOSFiT's `csm` engine, the forward and reverse shocks switch off abruptly, but only at points of a coarse time grid. This moved the likelihood by up to about 60 and produced false good fits. `Fit._exact_shutoff` in `models.py` adds grid points on either side of each switch. Afterwards, the likelihood of the best and random posterior wind and shell solutions changes by at most 0.2 on a grid 100 times finer.

The tidal disruption runs also differ between seeds (−28.9, −27.4, −22.6). The first two missed the better solution, so the text uses the deepest run and the independent check.

## Controls (all in `out/summary.json`)

| Control | Result |
|---|---|
| `pool.py`: importance sampling from a fitted mixture, a separate way to get ln Z | Agrees with the adopted runs to about 1 (0.2 for magnetar B, 1.4 for magnetar A) |
| `inj_*`: simulated nickel, shell and tidal disruption events at the real dates and errors, one each | Nickel, magnetar and shell within 2 of each other when nickel or the shell is true; tidal disruption 8 below nickel when it is true |
| `ztf_*`: ZTF only; `nog_*`: without ZTF g | Tidal disruption 11.4 and 11.7 below nickel; the rest within 4 |
| `zp_*`: floating ZTF zero levels | Tidal disruption 26 below nickel; the rest within 4 |
| `own_*`: my own ATLAS averages | Shell 6.9 below nickel (5.4 to 5.9 with the published ones) |
| `C_*`: ultraviolet cutoff added | Nickel unchanged; magnetar 4.5 below nickel |
| `W_tde`, `wide_tde.py`: tidal disruption with wider limits | 17.9 below nickel; best ln L worse by 12 |

## Radio

`radio.py` fits a self-absorbed spectrum (electron index 3) to the February 2026 ASKAP sub-bands in `radio-brightening-2026/band_flux.csv` and applies equations 11 and 12 of Chevalier (1998) with equal energies and a filling factor of 0.5. The table in the text uses 18 February 2026.
