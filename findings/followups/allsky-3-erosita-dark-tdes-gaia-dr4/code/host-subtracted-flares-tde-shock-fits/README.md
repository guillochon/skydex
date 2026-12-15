# Host-subtracted flare photometry, MOSFiT `tde_shock` fits and population context

Run everything from this folder (`scripts/` reads and writes `data/`, `out/` and `mosfit/` relative to it).
Python 3.11+ with numpy, scipy, astropy, matplotlib, h5py, requests, pyvo, photutils, sep, corner and Pillow.

## Inputs not stored here

- `TRIAD_DATA`: the `data/` folder of the triad's own repo,
  [Belzedar94/allsky-3-erosita-dark-tdes-gaia-dr4](https://github.com/Belzedar94/allsky-3-erosita-dark-tdes-gaia-dr4)
  (commit 635c153). It holds the CFHT/MegaCam and DECam cutouts used for difference imaging.
- `STANDALONE_DATA`: the `data/` folder of
  [Belzedar94/erass-j064449-gaia-dr4-decam-tde](https://github.com/Belzedar94/erass-j064449-gaia-dr4-decam-tde)
  (commit 04d8a52). Only `decam_g_2018Jan_709288_N27.fits` is used.
- MOSFiT, `tde-shock` branch of [guillochon/MOSFiT](https://github.com/guillochon/MOSFiT/tree/tde-shock), commit 6e409d3.
  Add the two filter rules in `mosfit/filterrules_additions.json` (Gaia DR3 G/BP/RP and CFHT MegaCam u/r/gri, SVO
  profiles) to the end of `mosfit/modules/observables/filterrules.json`.

## Steps

| Script | What it does | Output |
|---|---|---|
| `01_gaia_dr4.py` | Gaia DR4 source, variability and epoch photometry of the three nuclei (ESA archive TAP and DataLink) | `data/*_gaia_dr4_epoch.vot` |
| `02_scan_angles.py` | Adds the scan angle ψ of every transit, from `gaiadr4.commanded_scan_law` | `data/*_gaia_dr4_epoch_psi.ecsv` (included) |
| `04_gaia_hostsub.py` | Host model f(ψ) = a0 + a1 cos2ψ + a2 sin2ψ fitted to pre-flare transits only, subtracted from every G/BP/RP transit. Errors combine the formal error, extra scatter, host-fit error and the spread between constant, 2ψ and 1ψ+2ψ host models | `out/gaia_hostsub.ecsv` (included) |
| `05_plot_gaia.py`, `05b_plot_raw.py` | Host-subtracted and raw light curves | figures |
| `06_image_diff.py` | PSF-matched (Gaussian) CFHT/DECam difference photometry at the nucleus. Affine registration on common stars, zeropoints from SDSS DR18 (north) or Gaia DR4 synthetic photometry (south) with a colour term, 2×FWHM aperture plus an aperture-spread systematic | `out/image_diff_phot.ecsv` (included) |
| `06b_j064449_g2018jan.py` | Same, with the January 2018 DECam g image of J064449 as a reference | `out/image_diff_j064449_g2018jan.ecsv` (included) |
| `07_mosfit_events.py` | MOSFiT event files: Gaia G/BP/RP (S/N ≥ 3 as detections, otherwise 3σ limits; BP/RP outliers dropped), image fluxes, Milky Way E(B−V) | `mosfit/*.json` (included) |
| MOSFiT (run inside `mosfit/`) | `mosfit -e <event>.json -m tde_shock -N 300 -R --seed 1 --output-path fits/<event>` (dynesty) | `mosfit/fits/<event>/products/walkers.h5` |
| `08_plot_fits.py` | Light curves with posterior models; posterior medians | `out/mosfit_tde_shock_posteriors.json` (included) |
| `10_check_hostsub.py` | Host-subtraction checks: alternative host models, predicted modulation from the Legacy Surveys host shape, pre/post-flare residuals, Gaia vs image fluxes | printed report |
| `12_corner.py` | Weighted corner plots | figures |
| `13_population.py` | Comparison with Nicholl+2022 (MOSFiT, 32 TDEs) and Yao+2023 (ZTF, 33 TDEs) | `out/population_context.json` (included) |

`out/posterior_samples_<event>.csv` holds 1,500 draws from each weighted posterior, so the corner plots and parameter
summaries can be remade without rerunning MOSFiT. `data/literature/*.csv` are the parameter tables transcribed from
the arXiv sources of Nicholl et al. 2022 (Table 1) and Yao et al. 2023 (Tables 4 and 5).
