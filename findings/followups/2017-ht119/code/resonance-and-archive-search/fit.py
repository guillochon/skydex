"""Least-squares N-body fit of 2017 HT119 to ADES astrometry, with covariance and element uncertainties.

    python fit.py <ades.json> <out_prefix> [extra_obs.json ...]

Writes <out_prefix>_fit.npz (state, cov, t0), <out_prefix>_resid.csv and <out_prefix>_elements.json.
"""
import json, os, sys
import numpy as np
import rebound
from astropy.time import Time
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import orb

T0 = 2461200.5                         # MJD 61200 TDB, the MPC orbit epoch
FLOOR = 0.05                           # arcsec, added in quadrature to the reported rms


def mpc_guess(orb_json):
    k = json.load(open(orb_json))[0]["mpc_orb"][0]["KEP"]["coefficient_values"]
    a, e, i, node, peri, M = k
    s = rebound.Simulation()
    s.G = 1.0
    s.add(m=orb.GM["sun"])
    s.add(primary=s.particles[0], a=a, e=e, inc=np.radians(i), Omega=np.radians(node), omega=np.radians(peri),
          M=np.radians(M))
    p = s.particles[1]
    eps = np.radians(84381.448 / 3600)
    R = np.array([[1, 0, 0], [0, np.cos(eps), -np.sin(eps)], [0, np.sin(eps), np.cos(eps)]])
    sp, sv = orb.body_bary("sun", T0)
    return np.r_[R @ np.array(p.xyz) + sp, R @ np.array(p.vxyz) + sv]


def setup(obs):
    t = Time([o["t"] for o in obs], scale="utc")
    tdb = t.tdb.jd
    P = np.zeros((len(obs), 3))
    for stn in set(o["stn"] for o in obs):
        idx = [k for k, o in enumerate(obs) if o["stn"] == stn]
        P[idx] = orb.observer_bary(t[idx], stn)
    return tdb, P


def model(states, tdb, P):
    X = orb.propagate(states, T0, tdb)
    return orb.astrometric(X, P)


def resid(obs, ra, dec):
    ora = np.array([o["ra"] for o in obs])
    odec = np.array([o["dec"] for o in obs])
    dra = ((ora[:, None] - ra + 180) % 360 - 180) * np.cos(np.radians(odec))[:, None] * 3600
    ddec = (odec[:, None] - dec) * 3600
    return dra, ddec


def fit(obs, x0, use=None, n_iter=6):
    tdb, P = setup(obs)
    use = np.ones(len(obs), bool) if use is None else use
    sig = np.array([[np.hypot(o["sra"], FLOOR), np.hypot(o["sdec"], FLOOR)] for o in obs])
    steps = np.r_[np.full(3, 1e-6), np.full(3, 1e-9)]
    x = x0.copy()
    for it in range(n_iter):
        states = np.vstack([x] + [x + np.eye(6)[k] * steps[k] for k in range(6)])
        ra, dec, _ = model(states, tdb, P)
        dra, ddec = resid(obs, ra, dec)
        r = np.r_[dra[use, 0] / sig[use, 0], ddec[use, 0] / sig[use, 1]]
        J = np.zeros((len(r), 6))
        for k in range(6):
            J[:, k] = np.r_[(dra[use, k + 1] - dra[use, 0]) / sig[use, 0],
                            (ddec[use, k + 1] - ddec[use, 0]) / sig[use, 1]] / steps[k]
        N = J.T @ J
        dx = -np.linalg.solve(N, J.T @ r)
        x = x + dx
        chi2 = float(r @ r)
        print(f"iter {it}: chi2 {chi2:.2f}  |dx| pos {np.linalg.norm(dx[:3]):.2e} au")
        if np.linalg.norm(dx[:3]) < 1e-9:
            break
    states = np.vstack([x])
    ra, dec, dist = model(states, tdb, P)
    dra, ddec = resid(obs, ra, dec)
    r = np.r_[dra[use, 0] / sig[use, 0], ddec[use, 0] / sig[use, 1]]
    cov = np.linalg.inv(N)
    return x, cov, dra[:, 0], ddec[:, 0], float(r @ r), int(2 * use.sum() - 6), sig, dist[:, 0]


def element_stats(x, cov, n=400, seed=1):
    rng = np.random.default_rng(seed)
    clones = rng.multivariate_normal(x, cov, n)
    res = {}
    for prim in ("bary", "helio"):
        nom = orb.elements(x, T0, prim)
        cl = [orb.elements(c, T0, prim) for c in clones]
        res[prim] = {k: dict(value=nom[k], sigma=float(np.std([c[k] for c in cl]))) for k in nom}
    return res


if __name__ == "__main__":
    ades, prefix = sys.argv[1], sys.argv[2]
    obs = orb.load_ades(ades)
    for extra in sys.argv[3:]:
        obs += json.load(open(extra))
    obs.sort(key=lambda o: o["t"])
    excl = [e for e in os.environ.get("EXCLUDE", "").split(",") if e]
    obs = [o for o in obs if not any(o["t"].startswith(e) for e in excl)]
    print("excluded", excl, "n_obs", len(obs))
    x0 = mpc_guess(str(__import__("pathlib").Path(ades).with_name("orb.json")))
    x, cov, dra, ddec, chi2, dof, sig, dist = fit(obs, x0)
    print(f"chi2 {chi2:.2f} dof {dof}  rms {np.sqrt(np.mean(np.r_[dra, ddec] ** 2)):.3f} arcsec")
    np.savez(prefix + "_fit.npz", state=x, cov=cov, t0=T0, chi2=chi2, dof=dof)
    with open(prefix + "_resid.csv", "w") as f:
        f.write("utc,stn,band,ra_deg,dec_deg,sig_ra_arcsec,sig_dec_arcsec,dra_cosdec_arcsec,ddec_arcsec,delta_au\n")
        for o, a, b, s, d in zip(obs, dra, ddec, sig, dist):
            f.write(f"{o['t']},{o['stn']},{o['band']},{o['ra']:.6f},{o['dec']:.6f},{s[0]:.3f},{s[1]:.3f},"
                    f"{a:+.3f},{b:+.3f},{d:.4f}\n")
    el = element_stats(x, cov)
    el["epoch_tdb_jd"] = T0
    el["n_obs"] = len(obs)
    el["arc"] = [obs[0]["t"], obs[-1]["t"]]
    el["chi2"], el["dof"] = chi2, dof
    el["rms_arcsec"] = float(np.sqrt(np.mean(np.r_[dra, ddec] ** 2)))
    json.dump(el, open(prefix + "_elements.json", "w"), indent=1)
    for prim in ("bary", "helio"):
        print(prim, {k: f"{v['value']:.5f}+-{v['sigma']:.5f}" for k, v in el[prim].items()})
