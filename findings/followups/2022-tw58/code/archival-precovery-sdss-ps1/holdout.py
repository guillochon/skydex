"""Hold-out checks and the prediction uncertainty vs time.
1. Fit MPC + PS1 (no SDSS): predicted 2007-12-19 place vs the SDSS measurements.
2. Fit MPC + SDSS (no PS1): predicted places vs each PS1 measurement.
3. 1-sigma major axis of the sky-plane uncertainty, 1990-2030, for the MPC-only and the combined fits.
-> holdout.json"""
import json
import numpy as np
from astropy.time import Time
import orbitlib as O
import predict as P
import refit as R

f0 = np.load("fit_mpc.npz"); st0, t0 = f0["state"], float(f0["t0"])
new = json.load(open("new_obs.json"))
mpc = R.load_mpc()
out = {}
for name, keep, test in (("no_sdss", "F51", "645"), ("no_ps1", "645", "F51")):
    st, cov, *_ = R.run_fit(mpc + [o for o in new if o["stn"] == keep], st0, t0)
    np.savez(f"fit_{name}.npz", state=st, cov=cov, t0=t0)
    rows = []
    for o in new:
        if o["stn"] != test:
            continue
        p = P.run(f"fit_{name}.npz", [Time(o["utc"], scale="utc").jd], test, nclone=300)[0]
        e, n = O.tangent_offsets(o["ra"], o["dec"], p["ra"], p["dec"])
        rows.append(dict(src=o["src"], utc=o["utc"], meas_minus_pred_E=float(e), meas_minus_pred_N=float(n),
                         pred_sig_major=p["smaj"], pred_sig_minor=p["smin"], pred_pa=p["pa"], meas_sig=o["sig_ra"]))
        print(name, o["src"], f"{float(e):+.3f} {float(n):+.3f}  pred 1sig {p['smaj']:.3f} x {p['smin']:.3f}  meas sig {o['sig_ra']}")
    out[name] = rows
yrs = list(range(1990, 2031, 2))
jd = [Time(f"{y}-01-01").jd for y in yrs]
out["sigma_vs_year"] = dict(year=yrs, **{k: [r["smaj"] for r in P.run(f, jd, "500", nclone=300)]
                                         for k, f in (("mpc_only", "fit_mpc_only.npz"), ("combined", "fit_final.npz"))})
for y, a, b in zip(yrs, out["sigma_vs_year"]["mpc_only"], out["sigma_vs_year"]["combined"]):
    print(y, f"{a:8.3f} {b:8.4f}")
json.dump(out, open("holdout.json", "w"), indent=1)
