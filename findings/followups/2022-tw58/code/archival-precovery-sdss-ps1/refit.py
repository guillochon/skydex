"""Refit: MPC-held astrometry (22) plus new archival points (new_obs.json). Reports elements and 1-sigma
uncertainties (from 2000 covariance draws) for the MPC-only and the combined fit, and residuals.

new_obs.json: list of {utc, ra, dec, sig_ra, sig_dec, stn, src}
    python refit.py new_obs.json [exclude_src,...] -> refit.json
"""
import json, math, sys
import numpy as np
from astropy.time import Time
import orbitlib as O


def load_mpc():
    d = json.load(open("mpc_obs.json"))[0]["ADES_DF"]
    return [dict(utc=r["obstime"].rstrip("Z"), ra=float(r["ra"]), dec=float(r["dec"]), sig_ra=float(r["rmsra"]),
                 sig_dec=float(r["rmsdec"]), stn=r["stn"], src="MPC " + r["stn"]) for r in d]


def run_fit(obs, st0, t0):
    t = Time([o["utc"] for o in obs], scale="utc")
    ob = np.concatenate([O.observer_bary(t[[i]], o["stn"]) for i, o in enumerate(obs)])
    ra = np.array([o["ra"] for o in obs]); dec = np.array([o["dec"] for o in obs])
    sig = np.array([[o["sig_ra"], o["sig_dec"]] for o in obs])
    st, cov, e, n, chi2 = O.fit(st0, t0, t, ob, ra, dec, sig, verbose=False)
    return st, cov, e, n, chi2, sig


def element_stats(st, cov, t0, n=2000, seed=3):
    rng = np.random.default_rng(seed)
    dr = rng.multivariate_normal(st, cov, n)
    out = {}
    nom = O.helio_elements(st, t0)
    for fr in ("bary", "helio"):
        els = [O.helio_elements(s, t0)[fr] for s in dr]
        out[fr] = {k: dict(value=float(nom[fr][k]), sigma=float(np.std([x[k] for x in els])))
                   for k in ("a", "e", "i", "q", "Q", "node", "peri")}
    return out


if __name__ == "__main__":
    f0 = np.load("fit_mpc.npz"); st0, t0 = f0["state"], float(f0["t0"])
    new = json.load(open(sys.argv[1])) if len(sys.argv) > 1 and sys.argv[1] != "-" else []
    excl = sys.argv[2].split(",") if len(sys.argv) > 2 else []
    new = [o for o in new if o["src"] not in excl]
    res = {}
    for name, obs in (("mpc_only", load_mpc()), ("combined", load_mpc() + new)):
        st, cov, e, n, chi2, sig = run_fit(obs, st0, t0)
        res[name] = dict(n_obs=len(obs), chi2=chi2, dof=2 * len(obs) - 6, state=st.tolist(), cov=cov.tolist(),
                         t0_tdb=t0, elements=element_stats(st, cov, t0),
                         resid=[dict(utc=o["utc"], src=o["src"], dE=float(a), dN=float(b), sE=float(s[0]), sN=float(s[1]))
                                for o, a, b, s in zip(obs, e, n, sig)])
        np.savez(f"fit_{name}.npz", state=st, cov=cov, t0=t0)
        print(f"== {name}: {len(obs)} obs, chi2 {chi2:.1f} / {2*len(obs)-6}")
        for fr in ("bary", "helio"):
            el = res[name]["elements"][fr]
            print(f"  {fr}: " + "  ".join(f"{k} {el[k]['value']:.5f}+-{el[k]['sigma']:.5f}" for k in ("a", "e", "i", "q")))
        if name == "combined":
            for r in res[name]["resid"]:
                if not r["src"].startswith("MPC"):
                    print(f"   {r['utc'][:19]} {r['src']:24s} dE {r['dE']:+.3f} dN {r['dN']:+.3f}  (sig {r['sE']:.3f}, {r['sN']:.3f})")
    json.dump(res, open("refit.json", "w"), indent=1)
