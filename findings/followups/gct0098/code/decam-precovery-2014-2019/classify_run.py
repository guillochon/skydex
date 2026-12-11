"""Dynamical class of GCT0098 from an N-body fit: OrbitSift v0.1.0's REBOUND run (external.rebound_classes_run:
Sun + inner planets lumped, Jupiter..Neptune, DE440, MERCURIUS) and its Gladman et al. (2008) classifier
(dynamics.classify), started from this fit's state and covariance instead of OrbitSift's internal two-body fit.

    python classify_run.py fit.json out.json [--myr 10] [--clones 50] [--infl 1]
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time
import astropy.units as u

os.environ.setdefault("ORBITSIFT_CACHE", str(Path(__file__).parent / "cache"))
os.environ.setdefault("ORBITSIFT_CONTACT", "orbitsift precovery script")
from orbitsift import dynamics, external, orbit  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("fit")
ap.add_argument("out")
ap.add_argument("--myr", type=float, default=10.0)
ap.add_argument("--clones", type=int, default=50)
ap.add_argument("--infl", type=float, default=1.0)
a = ap.parse_args()
fit = json.load(open(a.fit))
t0 = fit["epoch_jd_tdb"]
st, cov = np.array(fit["state"]), np.array(fit["cov"])
with solar_system_ephemeris.set("de440s"):
    p, v = get_body_barycentric_posvel("sun", Time(t0, format="jd", scale="tdb"))
sun = np.r_[p.xyz.to_value(u.au), v.xyz.to_value(u.au / u.d)]
B = np.kron(np.eye(2), orbit.ECL)
x = B @ (st - sun)
C = B @ cov @ B.T
t = time.time()
run = external.rebound_classes_run(t0, x, C, a.myr * 1e6, a.clones, infl=a.infl)
k = dynamics.classify(run)
a0 = np.asarray(run["a"][0], float)
out = dict(fit=a.fit, myr=a.myr, clones=a.clones, infl=a.infl, seconds=round(time.time() - t), majority=k["cls"],
           agree=k["agree"], labels=k["labels"], des=k["des"], des_agree=k["des_agree"],
           a0_bary_nominal=float(a0[0]), removed=int(np.isfinite(np.asarray(run["t_rm"], float)).sum()), dE=run["dE"],
           da_10myr=[c["da"] for c in k["clones"]], best_res=[c["res"] for c in k["clones"]],
           res_frac=[c["frac"] for c in k["clones"]],
           a_min=[float(np.nanmin(run["a"][:, j])) for j in range(run["a"].shape[1])],
           a_max=[float(np.nanmax(run["a"][:, j])) for j in range(run["a"].shape[1])],
           q_min=[float(np.nanmin(np.asarray(run["a"][:, j]) * (1 - np.asarray(run["e"][:, j])))) for j in range(run["a"].shape[1])],
           step_yr=run["step_yr"])
json.dump(out, open(a.out, "w"), indent=1, default=float)
# the nominal orbit's barycentric a and q every 1 kyr (the run samples every step_yr)
ks = max(1, int(round(1000 / run["step_yr"])))
A = np.asarray(run["a"][::ks, 0], float)
Q = A * (1 - np.asarray(run["e"][::ks, 0], float))
with open(a.out.replace(".json", "_nominal_track.csv"), "w") as f:
    f.write("t_myr,a_bary_au,q_bary_au\n")
    for j in range(len(A)):
        f.write(f"{j * ks * run['step_yr'] / 1e6:.3f},{A[j]:.3f},{Q[j]:.3f}\n")
print(f"{k['cls']} ({k['agree']:.0%}); labels {k['labels']}; DES {k['des']} ({k['des_agree']:.0%}); "
      f"median da {np.median(out['da_10myr']):.2f} AU; removed {out['removed']}; {out['seconds']} s")
