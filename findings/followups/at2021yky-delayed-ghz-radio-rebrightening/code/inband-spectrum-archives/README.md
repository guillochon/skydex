# AT 2021yky: in-band radio spectrum, equipartition and archive checks

Python 3.12 with numpy, scipy, astropy, pandas, requests, pyvo, matplotlib and pillow.
Make a work folder with the subfolders `raw/vl`, `raw/vb`, `ztf`, `atlas`, `xrt` and `uvot` (about 1 GB in use),
and run every script from inside it, for example `python3 .../code/inband-spectrum-archives/vlass.py`.

| Step | Script | Does |
|---|---|---|
| 1 | `fetch/*.py` (run `vlass_tile` before `vlass_controls`) | Public downloads: VLASS cutouts and one tile (CADC), RACS catalogues (CASDA), LoTSS DR3 (ASTRON), ZTF and WISE (IRSA), Swift (HEASARC), GALEX (MAST), SDSS |
| 2 | `vlass.py` | Forced and fitted 3 GHz fluxes, blank positions, flux scale, in-band index |
| 3 | `vlass_controls.py` | In-band index of field sources against RACS-mid (1.37 GHz); writes `raw/vctl.json`, copied here as `vlass_controls.csv` |
| 4 | `equipartition.py` | Self-absorbed spectrum, radius, energy, density, speeds; writes `raw/mc.json`, copied here as `equipartition.json` |
| 5 | `wise.py`, then `limits.py` | WISE epochs against field stars (`wise_w1.csv`, `wise_w2.csv`), echo limits, ZTF seasons, X-ray statistics, scintillation estimate |
| 6 | `xray.py` | Swift XRT counts per visit, 2021-22 and 2024 |
| 7 | `uvot.py` | Swift UVOT in 2024 against GALEX, with 16 field sources (`uvot_controls.csv`) |
| 8 | `atlas.py` | ATLAS seasons at the target and a blank position (`atlas_nights.csv`) |
| 9 | `figure.py` | The figure |

ATLAS tables come from fallingstar-data.com (free account): forced photometry on difference images, MJD from 57200, at
16.959277 +27.314787 (`atlas/yky.txt`) and 16.966 +27.3205 (`atlas/blank1.txt`).

`fetch/lotss_racs_maps.py` also prints the LoTSS and RACS map values at the target and the map noise.

Notes

- Radius and energy follow from requiring the magnetic and electron energies to be in the ratio eps_B/eps_e, for emission at
  the self-absorption frequency. The function `bd` holds the closed form of Barniol Duran et al. (2013); radii agree within 10%.
- UVOT magnitudes are plain 5 arcsec aperture sums with no HEASoft corrections. They are only used relative to field sources.
- The late ASKAP fluxes are taken from the entry. The images need a CASDA login, which we did not have.
