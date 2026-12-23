"""Independent refit of the 17 published HV17020 positions (REBOUND, Sun + 8 planets, DE440s; nbody.py), leave-one-out tests
and a prediction helper.

    python orbit.py refit positions.csv refit.json

Error model as in the entry: per-position error plus a 0.025" term shared by each night, in quadrature.
"""
import csv, json, math, sys
import numpy as np
from astropy.time import Time
import nbody as NB

EPOCH = 2457965.0                       # TDB JD
START = np.array([57.41105451, 0.55034468, 0.48786773, 0.00078334411, 0.0029861035, 0.00068954775])


def load(path):
    r = list(csv.DictReader(open(path, encoding="utf-8-sig")))
    return dict(id=[x["obsSubID"] for x in r], t=Time([x["obsTime_utc"].rstrip("Z") for x in r], format="isot", scale="utc"),
                stn=np.array([x["stn"] for x in r]), ra=np.array([float(x["ra_deg"]) for x in r]),
                dec=np.array([float(x["dec_deg"]) for x in r]), sra=np.array([float(x["rmsRA_as"]) for x in r]),
                sdec=np.array([float(x["rmsDec_as"]) for x in r]), night=np.array([x["obsTime_utc"][:10] for x in r]))


def predict(state, t, stn, stm=False):
    """RA, Dec [deg] and, with stm, d(east, north ["])/d(state)."""
    obs = NB.observer_bary(t, stn)
    d, S = NB.model_radec(state, EPOCH, t, obs, variations=stm)
    ra, dec = NB.radec(d)
    if not stm:
        return ra, dec
    r = np.linalg.norm(d, axis=1)
    a, b = np.radians(ra), np.radians(dec)
    E = np.stack([-np.sin(a), np.cos(a), 0 * a], -1)
    N = np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1)
    J = np.stack([np.einsum("ti,tik->tk", E, S[:, :3]) / r[:, None], np.einsum("ti,tik->tk", N, S[:, :3]) / r[:, None]], 1)
    return ra, dec, J * 206264.806247


def resid(o, ra, dec):
    return np.stack([((o["ra"] - ra + 180) % 360 - 180) * np.cos(np.radians(o["dec"])), o["dec"] - dec], 1) * 3600


def cov_obs(o, m):
    same = (o["night"][m][:, None] == o["night"][m][None]) * 0.025 ** 2
    return np.diag(o["sra"][m] ** 2) + same, np.diag(o["sdec"][m] ** 2) + same


def fit(o, m=None, start=START, nit=8, prior=None):
    """Gauss-Newton. prior: optional 6x6 information matrix about START (used only when fewer than 3 seasons are fitted)."""
    m = np.ones(len(o["ra"]), bool) if m is None else m
    s = np.array(start, float)
    Wr, Wd = (np.linalg.inv(c) for c in cov_obs(o, m))
    D = np.array([1, 1, 1, 1e-3, 1e-3, 1e-3])
    for _ in range(nit):
        ra, dec, J = predict(s, o["t"][m], o["stn"][m], True)
        r = resid({k: o[k][m] for k in ("ra", "dec")}, ra, dec)
        A = J[:, 0].T @ Wr @ J[:, 0] + J[:, 1].T @ Wd @ J[:, 1]
        g = J[:, 0].T @ Wr @ r[:, 0] + J[:, 1].T @ Wd @ r[:, 1]
        if prior is not None:
            A = A + prior
            g = g + prior @ (START - s)
        ds = D * np.linalg.solve(A * np.outer(D, D), g * D)
        s = s + ds
        if np.abs(ds / D).max() < 1e-9:
            break
    C = np.linalg.inv(A * np.outer(D, D)) * np.outer(D, D)
    ra, dec = predict(s, o["t"][m], o["stn"][m])
    r = resid({k: o[k][m] for k in ("ra", "dec")}, ra, dec)
    chi2 = float(r[:, 0] @ Wr @ r[:, 0] + r[:, 1] @ Wd @ r[:, 1])
    return s, C, chi2, r


def elements(s):
    return NB.helio_elements(np.asarray(s), EPOCH)["bary"]


def element_errors(s, C):
    out, h = {}, 1e-3
    L = np.linalg.cholesky(C)
    for k in ("a", "q", "Q", "e", "i"):
        out[k] = float(np.sqrt(sum(((elements(s + h * L[:, j])[k] - elements(s - h * L[:, j])[k]) / 2 / h) ** 2 for j in range(6))))
    return out


def main():
    o = load(sys.argv[2])
    s, C, chi2, r = fit(o)
    res = dict(epoch_jd_tdb=EPOCH, state=s.tolist(), cov=C.tolist(), chi2=chi2, dof=2 * len(o["ra"]) - 6,
               rms_1d=float(np.sqrt((r ** 2).mean())), bary=elements(s), sigma=element_errors(s, C), tests={})
    print("ALL a %.2f +- %.2f q %.4f chi2 %.2f rms %.4f" % (res["bary"]["a"], res["sigma"]["a"], res["bary"]["q"], chi2, res["rms_1d"]))
    nights = sorted(set(o["night"]))
    groups = {n: o["night"] == n for n in nights}
    groups["2017 (3 nights)"] = np.array([n[:4] == "2017" for n in o["night"]])
    groups["2006+2020"] = np.array([n[:4] in ("2006", "2020") for n in o["night"]])
    groups["2011+2020"] = np.array([n[:4] in ("2011", "2020") for n in o["night"]])
    for name, g in groups.items():
        s1, C1, c1, _ = fit(o, ~g)
        el, er = elements(s1), element_errors(s1, C1)
        ra, dec, J = predict(s1, o["t"][g], o["stn"][g], True)
        off = resid({k: o[k][g] for k in ("ra", "dec")}, ra, dec)
        Jf = J.reshape(-1, 6)
        P = Jf @ C1 @ Jf.T
        Cr, Cd = cov_obs(o, g)
        n = g.sum()
        V = np.zeros((2 * n, 2 * n)); V[::2, ::2] = Cr; V[1::2, 1::2] = Cd
        x = off.reshape(-1)
        chi_pred = float(x @ np.linalg.solve(P + V, x))
        ell = [np.sqrt(np.linalg.eigvalsh(P[2 * k:2 * k + 2, 2 * k:2 * k + 2]))[::-1].tolist() for k in range(n)]
        res["tests"][name] = dict(n_left_out=int(n), a=el["a"], sig_a=er["a"], q=el["q"], sig_q=er["q"], chi2_fit=c1,
                                  offsets_as=off.tolist(), pred_1sigma_ellipse_as=ell, chi2_pred=chi_pred, dof_pred=int(2 * n))
        print(f"omit {name:16s} a {el['a']:.1f}+-{er['a']:.1f} q {el['q']:.3f}+-{er['q']:.3f} chi2_pred {chi_pred:.2f}/{2*n}",
              "offsets", np.round(np.hypot(*off.T), 3), "ellipse", np.round(ell[0], 3))
    json.dump(res, open(sys.argv[3], "w"), indent=1)


if __name__ == "__main__":
    main()
