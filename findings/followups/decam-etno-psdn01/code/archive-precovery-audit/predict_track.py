"""Clone track of PSDN01 from a fit (fit_orbit.py JSON): barycentric positions of the nominal orbit and N clones
(drawn from the covariance scaled by sqrt(chi2/dof) if > 1) every STEP days over [JD1, JD2] TDB.
Also writes heliocentric osculating elements at chosen epochs (for SSOIS 'orbel' searches).

    python predict_track.py FIT.json OUT.npz [N_CLONES]
"""
import json, math, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import orbitlib as O

fit = json.load(open(sys.argv[1]))
out = sys.argv[2]
ncl = int(sys.argv[3]) if len(sys.argv) > 3 else 500
x = np.array(fit["state"]); cov = np.array(fit["cov"])
scale = max(1.0, fit["chi2"] / fit["dof"])
rng = np.random.default_rng(2009)
states = np.vstack([x, rng.multivariate_normal(x, cov * scale, ncl)])
JD1, JD2, STEP = 2451544.5, 2461406.5, 1.0     # 2000-01-01 .. 2027-01-01
times = np.arange(JD1, JD2 + STEP, STEP)
pv = O.integrate_to(states, times)
np.savez_compressed(out, t_tdb=times, pv=pv.astype(np.float64), cov_scale=scale)

# heliocentric osculating elements (nominal) at epochs for SSOIS
from astropy.time import Time
el = {}
for ep in ["2010-07-01", "2013-07-01", "2016-07-01", "2019-07-01", "2022-07-01", "2025-07-01"]:
    jd = Time(ep, scale="tdb").jd
    k = int(np.argmin(abs(times - jd)))
    s = pv[k, 0]
    sun = O.sun_state(float(times[k]))
    e = O.elements(s, O.K2, sun)
    # mean anomaly from the helio state
    r = O.R_EQ2ECL @ (s[:3] - sun[:3]); v = O.R_EQ2ECL @ (s[3:] - sun[3:])
    rn = np.linalg.norm(r)
    ecc = e["e"]; a = e["a"]
    cosE = (1 - rn / a) / ecc
    sinE = (r @ v) / (ecc * math.sqrt(O.K2 * a))
    E = math.atan2(sinE, cosE)
    M = math.degrees(E - ecc * math.sin(E)) % 360
    el[Time(times[k], format="jd", scale="tdb").isot[:10]] = dict(a=e["a"], e=ecc, i=e["i"], node=e["node"], peri=e["peri"], M=M)
Path(out).with_suffix(".elements.json").write_text(json.dumps(el, indent=1))
print(json.dumps(el, indent=1))
