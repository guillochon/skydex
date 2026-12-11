"""Least-squares N-body orbit fit of GCT0098 (Sun + 8 planets, DE440s; light time; topocentric).

    python fit_orbit.py OBS.psv [OBS2.psv ...] --out fit.json [--epoch JD_TDB]

Weights: 1/rmsRA, 1/rmsDec from the ADES rows. Gauss-Newton with REBOUND variational equations.
Outputs: state and covariance at the epoch, residuals, heliocentric and barycentric elements with
1-sigma errors from 2000 linear covariance draws (each draw converted to elements).
"""
import argparse
import json

import numpy as np
from astropy.time import Time

import nbody as NB

AS = 206264.80624709636


def partials(d, stm):
    """d (T,3) topocentric vector; stm (T,6,6). Returns model ra,dec and d(ra cos dec, dec)/d(state) in arcsec."""
    x, y, z = d[:, 0], d[:, 1], d[:, 2]
    rho2 = x * x + y * y
    r2 = rho2 + z * z
    rho = np.sqrt(rho2)
    dra = np.stack([-y / rho2, x / rho2, np.zeros_like(x)], -1) * (rho / np.sqrt(r2))[:, None]  # times cos dec
    ddec = np.stack([-x * z / (r2 * rho), -y * z / (r2 * rho), rho / r2], -1)
    J_ra = np.einsum("ti,tij->tj", dra, stm[:, :3, :]) * AS
    J_de = np.einsum("ti,tij->tj", ddec, stm[:, :3, :]) * AS
    return J_ra, J_de


def residuals(state, t0, obs, oxyz, variations=False):
    d, stm = NB.model_radec(state, t0, obs["t"], oxyz, variations=variations)
    ra, dec = NB.radec(d)
    dra = ((obs["ra"] - ra + 180) % 360 - 180) * np.cos(np.radians(obs["dec"])) * 3600
    dde = (obs["dec"] - dec) * 3600
    return dra, dde, d, stm


def fit(obs, state0, t0, n_iter=8, clip=None):
    oxyz = NB.observer_bary(obs["t"], obs["stn"])
    state = np.array(state0, float)
    use = np.ones(len(obs["ra"]), bool)
    for it in range(n_iter):
        dra, dde, d, stm = residuals(state, t0, obs, oxyz, variations=True)
        J_ra, J_de = partials(d, stm)
        w_ra, w_de = 1 / obs["sra"], 1 / obs["sdec"]
        A = np.vstack([J_ra[use] * w_ra[use, None], J_de[use] * w_de[use, None]])
        b = np.r_[dra[use] * w_ra[use], dde[use] * w_de[use]]
        # scale columns for conditioning
        sc = np.linalg.norm(A, axis=0)
        dx, *_ = np.linalg.lstsq(A / sc, b, rcond=None)
        dx /= sc
        state = state + dx
        if np.max(np.abs(dx[:3])) < 1e-10 and np.max(np.abs(dx[3:])) < 1e-13:
            break
    dra, dde, d, stm = residuals(state, t0, obs, oxyz, variations=True)
    J_ra, J_de = partials(d, stm)
    A = np.vstack([J_ra[use] / obs["sra"][use, None], J_de[use] / obs["sdec"][use, None]])
    cov = np.linalg.inv(A.T @ A)
    chi2 = float(np.sum((dra[use] / obs["sra"][use]) ** 2 + (dde[use] / obs["sdec"][use]) ** 2))
    return state, cov, dra, dde, chi2, it + 1


def element_stats(state, cov, t0, n=2000, seed=1):
    rng = np.random.default_rng(seed)
    draws = rng.multivariate_normal(state, cov, size=n)
    keys = ["a", "e", "i", "node", "peri", "q", "Q"]
    out = {}
    nom = NB.helio_elements(state, t0)
    vals = {c: {k: [] for k in keys} for c in ("helio", "bary")}
    for s in draws:
        el = NB.helio_elements(s, t0)
        for c in vals:
            for k in keys:
                vals[c][k].append(el[c][k])
    for c in vals:
        out[c] = {k: {"value": nom[c][k], "sigma": float(np.std(vals[c][k], ddof=1))} for k in keys}
        out[c]["M"] = nom[c]["M"]
        out[c]["Tperi_jd"] = nom[c]["Tperi_jd"]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("psv", nargs="+")
    ap.add_argument("--start", default="GCT0098_orbit.json", help="OrbitSift orbit JSON for the starting state")
    ap.add_argument("--epoch", type=float, default=2460712.5, help="fit epoch JD TDB (default 2025-02-06, as Find_Orb)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    obs_list = [NB.read_psv(p) for p in a.psv]
    obs = {k: np.concatenate([o[k] for o in obs_list]) for k in ("ra", "dec", "sra", "sdec", "stn")}
    obs["t"] = Time(np.concatenate([o["t"].utc.jd for o in obs_list]), format="jd", scale="utc")
    o = np.argsort(obs["t"].jd)
    obs = {k: (v[o]) for k, v in obs.items()}
    st = json.load(open(a.start))["orbit"]
    s0 = np.r_[st["x0"], st["v0"]]
    # move the start state to the requested epoch
    pos, vel, _ = NB.propagate(s0, st["t0_jd_tdb"], [a.epoch])
    s0 = np.r_[pos[0, 0], vel[0, 0]]
    state, cov, dra, dde, chi2, nit = fit(obs, s0, a.epoch)
    els = element_stats(state, cov, a.epoch)
    res = {
        "n_obs": int(len(dra)), "iterations": nit,
        "arc": [obs["t"][0].isot, obs["t"][-1].isot], "arc_days": float(obs["t"][-1].jd - obs["t"][0].jd),
        "epoch_jd_tdb": a.epoch, "frame": "barycentric ICRS, au, au/day",
        "state": state.tolist(), "cov": cov.tolist(),
        "chi2": chi2, "chi2_dof": chi2 / (2 * len(dra) - 6),
        "rms_arcsec": float(np.sqrt(np.mean(np.r_[dra, dde] ** 2))),
        "max_abs_resid_arcsec": float(np.max(np.hypot(dra, dde))),
        "residuals": [{"time_utc": t.isot, "stn": s, "dRAcosDec": float(x), "dDec": float(y)}
                      for t, s, x, y in zip(obs["t"], obs["stn"], dra, dde)],
        "elements": els,
        "model": "REBOUND IAS15, Sun + 8 planets (DE440s), barycentric; light time; topocentric observer",
        "inputs": a.psv,
    }
    k = max(1.0, res["chi2_dof"]) ** 0.5
    res["sigma_scale"] = k
    res["note"] = "elements[*][*].sigma are formal; multiply by sigma_scale = sqrt(max(1, chi2/dof)) for the scaled errors"
    json.dump(res, open(a.out, "w"), indent=1)
    for c in ("bary", "helio"):
        e = els[c]
        print(c, " ".join(f"{k} {e[k]['value']:.5f}+-{e[k]['sigma']:.5f}" for k in ("a", "e", "i", "q", "Q")))
    print(f"n {len(dra)} rms {res['rms_arcsec']:.3f}\" max {res['max_abs_resid_arcsec']:.3f}\" chi2/dof {res['chi2_dof']:.2f}")


if __name__ == "__main__":
    main()
