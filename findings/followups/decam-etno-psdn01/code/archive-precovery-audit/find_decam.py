"""List public DECam InstCal exposures whose field holds PSDN01's predicted position, using p9watch.decam.find_exposures
driven by the N-body clone cloud (trackeph.P9Track). Adds the predicted V, 1-sigma, and whether the exposure is
one of the 12 already in the skydex ADES file.

    python find_decam.py TRACK.npz OUT.json [MJD_LO] [MJD_HI]
"""
import json, sys, time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackeph as T

trk = T.Track(sys.argv[1])
dossier = T.patch_p9watch(trk.pv.shape[1])
from p9watch import decam

lo = float(sys.argv[3]) if len(sys.argv) > 3 else decam.DECAM_START
hi = float(sys.argv[4]) if len(sys.argv) > 4 else 61384.0
decam.DECAM_START = lo
tr = T.P9Track(trk)
t0 = time.time()
exps, nq = decam.find_exposures(tr, 58500.0, hi + 365)
print(f"{len(exps)} exposures from {nq} archive searches in {time.time() - t0:.0f} s")
known = {"815150", "815738", "815761", "928614", "932707", "958680", "1178936", "1264466", "1364004", "1364033",
         "1365593", "1365622"}
if exps:
    ep = dossier.ephemeris(tr, np.array([e["mjd"] for e in exps]), n_mc=300)
    for e, a, R, D in zip(exps, ep["a"], ep["R"], ep["delta"]):
        e["sigma_major"] = float(a)
        e["V_pred"] = float(T.O.v_mag(T.H_V, float(R), float(D), 1.0))
exps.sort(key=lambda e: e["mjd"])
Path(sys.argv[2]).write_text(json.dumps(exps, indent=1))
for e in exps:
    print(f"{e['mjd']:.4f} {e['band']} {e['exptime']:6.1f}s {e['file']}  sig {e['sigma_major']:.2f}\" V {e['V_pred']:.2f}")
