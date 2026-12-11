"""Old (2020-2025 discovery arc) versus new (with the 2014-2019 precoveries) orbit of GCT0098.

    python compare.py fit_old.json fit_new.json new_obs.psv out.json

Elements and 1-sigma (formal and scaled by sqrt(chi2/dof)); 1-sigma sky-plane major axis of 500 clones at chosen
epochs; for every new point, its offset from the old fit's prediction against the prediction + measurement error.
"""
import json
import math
import sys

import numpy as np
from astropy.time import Time

import nbody as NB
import predict as P

old, new = (json.load(open(f)) for f in sys.argv[1:3])
obs = NB.read_psv(sys.argv[3])
out = {"elements": {}, "sky_sigma_arcsec": {}, "new_points_vs_old_fit": []}
for c in ("bary", "helio"):
    for k in ("a", "e", "i", "q", "Q"):
        eo, en = old["elements"][c][k], new["elements"][c][k]
        out["elements"][f"{c}_{k}"] = dict(old=eo["value"], old_sigma=eo["sigma"], old_sigma_scaled=eo["sigma"] * old["sigma_scale"],
                                         new=en["value"], new_sigma=en["sigma"], new_sigma_scaled=en["sigma"] * new["sigma_scale"],
                                         shrink=eo["sigma"] / en["sigma"])
out["arc_old"], out["arc_new"] = old["arc"], new["arc"]
out["n_old"], out["n_new"] = old["n_obs"], new["n_obs"]
out["rms_old"], out["rms_new"] = old["rms_arcsec"], new["rms_arcsec"]
out["chi2_dof_old"], out["chi2_dof_new"] = old["chi2_dof"], new["chi2_dof"]
ep = ["2006-11-23T10:07:00", "2010-01-01T00:00:00", "2013-03-10T02:20:00", "2027-01-01T00:00:00", "2035-01-01T00:00:00"]
t = Time(ep)
for name, f in (("old", old), ("new", new)):
    ra, de, *_ = P.clone_track(f, t, n=500)
    for k, e in enumerate(ep):
        dx = ((ra[k] - ra[k, 0] + 180) % 360 - 180) * math.cos(math.radians(de[k, 0])) * 3600
        dy = (de[k] - de[k, 0]) * 3600
        w = np.linalg.eigvalsh(np.cov(np.vstack([dx[1:], dy[1:]])))
        out["sky_sigma_arcsec"].setdefault(e[:10], {})[name] = float(math.sqrt(w[-1]))
ra, de, *_ = P.clone_track(old, obs["t"], n=500, stn="W84")
for k in range(len(obs["ra"])):
    dx = ((obs["ra"][k] - ra[k] + 180) % 360 - 180) * math.cos(math.radians(obs["dec"][k])) * 3600
    dy = (obs["dec"][k] - de[k]) * 3600
    C = np.cov(np.vstack([dx[1:], dy[1:]])) + np.eye(2) * obs["sra"][k] ** 2
    o = np.array([dx[0], dy[0]])
    out["new_points_vs_old_fit"].append(dict(time=obs["t"][k].isot, dRA=float(o[0]), dDec=float(o[1]),
                                             sep=float(np.hypot(*o)), mahalanobis=float(np.sqrt(o @ np.linalg.solve(C, o)))))
json.dump(out, open(sys.argv[4], "w"), indent=1)
for k, v in out["elements"].items():
    print(f"{k}: {v['old']:.5f} +- {v['old_sigma']:.5f} -> {v['new']:.5f} +- {v['new_sigma']:.5f} (x{v['shrink']:.2f})")
print(json.dumps(out["sky_sigma_arcsec"]))
for p in out["new_points_vs_old_fit"]:
    print(p["time"][:19], f"{p['sep']:.3f}\" maha {p['mahalanobis']:.2f}")
