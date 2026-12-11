"""How much each archival set adds: N-body fits to the MPC-held data plus SDSS only, plus PS1 only, and plus both.
-> subset_fits.json (barycentric and heliocentric a, e, q with 1-sigma from covariance draws)"""
import json
import numpy as np
import refit as R

f0 = np.load("fit_mpc.npz"); st0, t0 = f0["state"], float(f0["t0"])
new = json.load(open("new_obs.json"))
sets = {"mpc_only": [], "mpc_sdss": [o for o in new if o["stn"] == "645"],
        "mpc_ps1": [o for o in new if o["stn"] == "F51"], "mpc_sdss_ps1": new}
out = {}
for name, extra in sets.items():
    obs = R.load_mpc() + extra
    st, cov, e, n, chi2, sig = R.run_fit(obs, st0, t0)
    el = R.element_stats(st, cov, t0)
    out[name] = dict(n_obs=len(obs), chi2=chi2, elements={fr: {k: el[fr][k] for k in ("a", "e", "q")} for fr in el})
    b = el["bary"]
    print(f"{name:13s} n {len(obs)}  bary a {b['a']['value']:.4f}+-{b['a']['sigma']:.4f}  e {b['e']['value']:.6f}+-{b['e']['sigma']:.6f}"
          f"  q {b['q']['value']:.4f}+-{b['q']['sigma']:.4f}")
json.dump(out, open("subset_fits.json", "w"), indent=1)
