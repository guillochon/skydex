# Ground-based optical photometry of c5, 2006–2023

| File | What it is |
|---|---|
| `frames.csv` | Every NOIRLab frame fitted: used or rejected, share of c5's light on observed pixels, fluxes, archive md5 |
| `nightly.json` | Per-frame, nightly and grouped fluxes with blank-position errors and constant-star checks |
| `injections.json` | Artificial-star recoveries at c5 (2 μJy, star image taken from each frame) |
| `recurrence.py`, `recurrence.json` | Periodic-model test, runs from `nightly.json` |
| `figures.py`, `stamps.json` | Makes both figures from committed files |
| `hst_template.py` | Cuts the 2014 Hubble images (MAST `jcfp02010`, `jcfp02020`) and converts them to μJy per pixel |
| `scene_fit.py` | Fits one ground-based frame with the 2014 Hubble scene |
| `combine.py`, `inject.py` | Nightly combination and artificial-star test |

`python3 recurrence.py` and `python3 figures.py OUTDIR` run as committed (numpy, matplotlib, pillow).

The photometry scripts need images that are not committed. `scene_fit.py` expects the Hubble cutouts in `hst/`, each frame's data-quality plane in `dq/<file>.fits`, and the parent finding's `dolphot-c5-2379.csv` star list. NOIRLab frames and masks can be fetched with the md5 values in `frames.csv` from `https://astroarchive.noirlab.edu/api/retrieve/<md5>/`. The VST stack is ESO product `ADP.2026-04-23T07:57:33.459`. The scripts are the ones used, with folder names tidied; they were not replayed from a clean checkout.

**Mask check.** A bright star south of c5 leaves a saturation trail along the detector columns through c5. The NOIRLab pipelines fill those pixels by interpolation, so the calibrated images look normal but hold no information on c5. `scene_fit.py` drops every pixel with a non-zero data-quality flag and rejects frames that lose c5's core.
