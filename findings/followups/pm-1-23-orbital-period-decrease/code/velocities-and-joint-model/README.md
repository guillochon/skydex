# PM 1-23: velocities and joint model

Python 3.12 with numpy, scipy, numba (fits), astropy (reduction).

- `fit.py fit` fits every model and writes `results.csv` (about 40 s, 3 processes).
- `fit.py profile` fixes the sum of the two orbital speeds and refits the contact model: `mass_profile.csv`.
- `fit.py variants` changes one assumption at a time: `variants.csv`.
- `sine.py` fits the velocities alone.
- `binary_model.py` is the model: Roche surfaces, gravity and limb darkening, mutual heating, eclipses, and absorption by a wind (density falling as 1/(r(r-R))). `check_model.py` tests it against formulas.
- `phoebe_check.py` makes the PHOEBE 2.4.17 curves. Without wind, the two codes differ by 0.0004 mag rms (detached), 0.0013 (nearly filling) and 0.0018 (contact).
- `reduce.py` and `measure.py` go from ESO files to `velocities.csv`. The spectra are not included. Raw FORS2 frames, arcs, flats and line lists come from the ESO archive (`raw2/`), and reduced spectra of 2023 September from ESO Phase 3 (`spec/`).

Phase 0 is the deeper dip, using the clock of the Harvard-plate follow-up. Light curves are ASAS-SN g and V and ZTF r, folded and averaged in phase.

Model names: `contactw` contact; `doublew` both stars just filling their lobes; `semi1w` absorption star filling; `semi2w` wind star filling; `detw` detached; `pseudo` a round opaque wind larger than the wind star. All include wind absorption. `fill1` is the fill-out (0 to 1) for contact and the lobe fraction otherwise. For lobe-filling stars, `fill1`/`fill2` are placeholders.

Fixed or limited by choice, after seeing the data:
- O III velocities after phase 0.84 are left out of the joint fit (poor line fits).
- The wind star is at least as hot as the absorption star (35,000 K).
- Wind star speed 285 +- 55 km/s; rotation of the absorption star 140 +- 30 km/s; its undiluted He II 4542 strength 0.75 +- 0.20 A (0.55 A observed).
- Error floor 0.008 mag, and one free sine term for the unequal maxima.
