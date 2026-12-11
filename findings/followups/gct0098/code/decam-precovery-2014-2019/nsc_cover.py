"""Which NSC DR2 exposures (DECam, 2012-2019) contain the predicted position of GCT0098, and how deep they are.

    python nsc_cover.py fit.json exposures.csv.gz out.csv
Prediction: N-body clones (predict.clone_track) topocentric at W84, mid-exposure. In field: < 1.08 deg from the
exposure centre (DECam radius; chip gaps not modelled here: the catalogue query decides).
"""
import sys
import json
import numpy as np
import pandas as pd
from astropy.time import Time

import predict as P

fit = json.load(open(sys.argv[1]))
ex = pd.read_csv(sys.argv[2])
ex["mid"] = ex.mjd + ex.exptime / 2 / 86400
t = Time(ex.mid.values, format="mjd", scale="utc")
ra, dec, r, delta, phase, elong, V = P.clone_track(fit, t, n=200, stn="W84")
r99, sx, sy = P.extent99(ra, dec)
c = np.cos(np.radians(dec[:, 0]))
sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(dec[:, 0])) * np.sin(np.radians(ex.dec)) +
                                   np.cos(np.radians(dec[:, 0])) * np.cos(np.radians(ex.dec)) *
                                   np.cos(np.radians(ra[:, 0] - ex.ra)), -1, 1)))
ex["pred_ra"], ex["pred_dec"], ex["sep_deg"], ex["V"], ex["r99"] = ra[:, 0], dec[:, 0], sep, V, r99
out = ex[ex.sep_deg < 1.08].sort_values("mid")
out.to_csv(sys.argv[3], index=False, float_format="%.6f")
print(out[["exposure", "mid", "filter", "exptime", "depth95", "sep_deg", "V", "r99", "pred_ra", "pred_dec"]].to_string())
