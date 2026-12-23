#!/bin/sh
# Steps in order. Python 3.11 with numpy 1.x/2.x, scipy, astropy, rebound 5.2.5, sep, jplephem, matplotlib, pillow, requests.
# Needs de440s.bsp (JPL) in ~/hv17020/, about 2.5 GB of images and maps under ~/hv17020, and, for the Subaru steps, a registered
# HSC-SSP PDR3 account in a file named by HSC_ENV_FILE (SUBARU_HSC_ACCOUNT=..., SUBARU_HSC_PASSWORD=...). At most 4 workers.
set -e
cd "$(dirname "$0")"; W=~/hv17020; M=$W/maps; POS=../../../../code/hv17020/positions.csv; mkdir -p $W/cfht $W/decam $W/hsc $M $W/clones
# 1. refit of the 17 published positions, leave-one-epoch-out, staged linkage tests, track
python orbit.py refit $POS refit.json; python stage_tests.py $POS stage_tests.json; python track.py refit.json track.csv
# 2. archives
python ssois_search.py refit.json ssois.tsv; python noirlab_search.py refit.json track.csv noirlab.csv; python cadc_direct.py refit.json cadc_direct.csv; python trim.py
python cfht_fetch.py refit.json ssois.tsv $W/cfht cfht_ccds.csv
python decam_find.py refit.json noirlab.csv decam_ccds.csv; python decam_fetch.py decam_ccds.csv $W/decam
python hsc_find.py refit.json ssois.tsv hsc_ccds.csv; python hsc_fetch.py hsc_ccds.csv $W/hsc
# 3. flux maps at the prediction (writes meas_*.json), static-sky maps, stacks and decoys
for k in cfht hsc decam; do python maps.py refit.json $k ${k}_ccds.csv $W/$k $M; done
python static.py $M meas_cfht.json meas_hsc.json meas_decam.json
for k in cfht hsc decam all; do python stack.py $M stack_$k.json groups_$k.json; done
# 4. positions, planted-source errors, empty-spot check, new fit, draft ADES
python astrometry.py refit.json groups_astrom.json astrom.json; python inject.py refit.json groups_astrom.json astrom.json $M inject.json
python blank_hsc.py astrom.json blank_hsc.json meas_cfht.json meas_decam.json
python newfit.py $POS astrom.json newfit.json; python make_ades.py newfit.json hv17020_new_positions_ades_draft.psv
# 5. 100 Myr, nominal + 51 clones
for s in 0 1 2 3; do python clones.py newfit_state.json $W/clones/c$s.json $s 13 100 & done; wait
python clones_summary.py clones_summary.json $W/clones/c0.json $W/clones/c1.json $W/clones/c2.json $W/clones/c3.json
python figure.py $M ../../assets/archival-tracks/track-stacks.png
