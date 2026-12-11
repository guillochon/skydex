#!/bin/sh
# GCT0098 precovery: the order the steps were run (2026-12-10). Python 3.12 with
#   pip install "orbitsift[plots,rebound] @ git+https://github.com/gioelecerati/OrbitSift@v0.1.0" jplephem pandas requests
# Inputs: gct0098.psv = findings/code/gct0098/gct0098_ades_sent_20261210.psv (the discovery arc).
# Needs the NOIRLab Source Catalog DR2 exposure table of the track box (nsc_exposures_track_box.csv: OrbitSift v0.1.0 `precover` fetched it from Data Lab, nsc_dr2.exposure in RA 111-135, Dec 0-10).
set -e
cp ../../../../code/gct0098/gct0098_ades_sent_20261210.psv gct0098.psv
orbitsift fit gct0098.psv --samples 500                                    # starting state for fit_orbit.py (GCT0098_orbit.json)
python fit_orbit.py gct0098.psv --out fit_old.json                         # N-body fit, discovery arc only
python predict.py fit_old.json --start 1950-01-01 --end 2026-01-01 --step 30 --out pred_old.csv
python nsc_cover.py fit_old.json nsc_exposures_track_box.csv nsc_cover.csv       # NSC DR2 exposures holding the prediction
python nsc_match.py nsc_cover.csv nsc_match.json 30                        # NSC DR2 detections there
python decam_find.py fit_old.json 2012-09-01 2020-02-04 decam_found.csv    # all public DECam exposures (archive search)
python ssois_orbel.py fit_old.json ssois_1999_2020.tsv                     # CADC SSOIS, every archive it indexes
python measure_decam.py fit_old.json targets.csv decam_meas.json ccd       # forced PSF measurements on the CCDs
python static_check.py decam_meas.json static_ls.json                      # Legacy Surveys DR10 coadd sources
python decoys.py decam_meas.json decoys.json                               # decoy positions on the same CCDs
python make_ades.py decam_meas.json nsc_match.json gct0098_precovery_ades_draft.psv new_obs.csv
python fit_orbit.py gct0098.psv gct0098_precovery_ades_draft.psv --out fit_new.json
python compare.py fit_old.json fit_new.json gct0098_precovery_ades_draft.psv compare.json
python classify_run.py fit_old.json classify_old.json
python classify_run.py fit_new.json classify_new.json
python figure.py fit_new.json gct0098_precovery_ades_draft.psv gct0098.psv decam_meas.json classify_new.json gct0098_precovery.png
