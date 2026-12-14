# SPHEREx host spectra: reproduction

Requirements: Python 3.10+ with `astropy numpy scipy matplotlib requests pyvo psutil`.
For example, put `uv run --with astropy,numpy,scipy,matplotlib,requests,pyvo,psutil` in front of each command.

| Step | Script | Writes |
|---|---|---|
| 1 | `01_framelist.py` | `frames_*.csv`: every SPHEREx L2 frame covering each host (IRSA TAP) |
| 2 | `02_download.py` | IRSA cutouts, 0.03 deg, into `$SPHEREX_WORK/cutouts/` (default `./work`, about 260 MB, not committed) |
| 3 | `03_photometry.py` | `neighbours_*.csv` (CatWISE2020) and `phot_*.csv` (one row per frame) |
| 4 | `04_spectra.py` | `spectrum_*.csv` (binned) and `spherex_host_spectra.png` |
| 5 | `05_variability.py` | Prints the flux in each season relative to the mean, and the D3/D4 step |

Steps 3-5 reproduce the committed CSVs byte for byte from the same cutouts.

## Columns

`phot_*.csv`:

| Column | Meaning |
|---|---|
| `lam`, `dlam` | Wavelength and bandwidth (µm), from the spectral WCS at the host |
| `flux_ujy`, `err_ujy` | Host flux and error (µJy), from a PSF fit |
| `chi2r` | Reduced χ² of the cutout fit |
| `det` | Detector |
| `collection` | `spherex_dr1` or `spherex_qr3` |

`spectrum_*.csv`:

| Column | Meaning |
|---|---|
| `lam_um` | Bin centre (µm), observed frame; `lam_rest_um` is the rest frame |
| `flux_ujy`, `err_ujy` | 3σ-clipped weighted mean flux and error. The error is inflated by √χ²ᵣ when χ²ᵣ > 1 |
| `n` | Number of frames in the bin |
