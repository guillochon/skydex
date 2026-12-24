# PM 1-23: Gaia DR4 spectra around the orbit

Python 3.12 with numpy, scipy, pandas, astropy, requests, matplotlib and gaiaxpy (only for its DR4 wavelength table). `steady_light.py` also needs numba. The scripts read tables and the fit code of the `velocities-and-joint-model` follow-up next to this folder.

1. `fetch.py` downloads the 39 RVS and 84 BP/RP visits into `data/` (not committed).
2. `lines.py` measures how the BP/RP shape changes when the star dims. Writes `line_response.csv` and the figure (about 1 minute).
3. `rvs_stack.py 120` shifts and stacks the RVS visits. Arguments used: 50, 120 and 300 (line width, km/s). Writes `rvs_scan_*.csv`.
4. `steady_light.py` repeats the joint fit with a steady share of light. `contactw` is contact; `doublew` is both stars just filling their lobes.

How the line response works: each visit is divided by its total. Each sample is fitted against z = 1/continuum - 1 and time. The continuum is the folded ASAS-SN g (BP) or ZTF r (RP) light curve, not Gaia's own flux. The bump at each line is a Gaussian on a quadratic. `ratio` divides it by the average strength in VLT spectra (`vlt_strengths.csv`: 54.3 A at mean light for the blend, 45 A for H-alpha). Ratio 1 means constant line light; 0 means the line dims like the star.

`injected ratio` rows add fake lines after scrambling the phases. Errors are from resampling the visits.
