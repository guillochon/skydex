#!/usr/bin/env bash
# Rebuild every table in this folder. Needs Python 3.11+ with numpy, scipy, astropy, rebound, requests, matplotlib.
# Run from this folder. Archive downloads and cutouts are cached in sdss/, ps1cache/ and gaia_cache/ (not committed).
set -e
python fetch_mpc.py                     # MPC observations and orbit -> mpc_obs.json, mpc_orb.json
python fit0.py                          # N-body fit to the MPC-held data -> fit_mpc.npz
python ssois_query.py                   # every archive image SSOIS lists, 1990-2026 -> ssois_images.csv
python noao_match.py fit_mpc.npz        # NOIRLab exposures holding the position -> noao_hits.json
python eso_match.py fit_mpc.npz         # ESO frames holding the position -> eso_hits.json
python fetch_sdss.py                    # SDSS DR17 frames of runs 7243 and 7265
python sdss_search.py fit_mpc.npz       # blind search along the MPC-only uncertainty strip
python sdss_measure.py fit_mpc.npz      # first pass of the SDSS positions -> sdss_meas.json
python ps1_forced.py fit_mpc.npz        # PS1 warp-minus-stack stamps -> ps1_warps.json, ps1_forced.json
python ps1_stack.py fit_mpc.npz         # per-night stacks -> ps1_stack.json
python collect.py && python refit.py new_obs.json && cp fit_combined.npz fit_final.npz && cp refit.json refit_final.json
# second pass with the combined orbit (the published tables)
python sdss_measure.py fit_final.npz
python ps1_forced.py fit_final.npz && python ps1_stack.py fit_final.npz
python collect.py && python refit.py new_obs.json && cp fit_combined.npz fit_final.npz && cp refit.json refit_final.json
python sdss_decoys.py                   # chance-coincidence rate in the SDSS search strip -> sdss_decoys.json
python sdss_stationary.py               # is the SDSS source a fixed star? -> sdss_stationary.json
python ps1_catalog.py fit_final.npz && python ps1_match.py fit_final.npz 4   # PS1 DR2 catalog check
python holdout.py                       # leave-one-archive-out predictions -> holdout.json
python subset_fits.py                   # what each archive adds -> subset_fits.json
python twobody_check.py fit_final.npz   # two-body vs N-body over the arc
python dyn_class.py fit_final.npz 24    # 10 Myr dynamical class -> dyn_class.json
python dyn_class.py fit_mpc_only.npz 24 10e6 _mpc_only
python make_ades.py                     # draft ADES PSV (not submitted)
python make_figure.py                   # 2022tw58_precovery.png
