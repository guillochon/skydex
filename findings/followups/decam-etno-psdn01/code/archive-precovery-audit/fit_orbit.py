"""Fit the PSDN01 orbit to an ADES file (or several) with orbitlib. Gauss-Newton with a finite-difference Jacobian
(the nominal and 6 displaced states integrated together as test particles).

    python fit_orbit.py OUT.json ADES [ADES ...] [--drop ID,ID] [--floor ARCSEC] [--stations W84,F51]
Output JSON: state, covariance, residuals, chi2, elements (bary + helio) with 1-sigma from 4,000 covariance clones.
"""
import argparse, json, math, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import orbitlib as O

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("ades", nargs="+")
ap.add_argument("--drop", default="")
ap.add_argument("--floor", type=float, default=0.0)
ap.add_argument("--stations", default="")
ap.add_argument("--guess", default="")
a = ap.parse_args()

rows = []
for f in a.ades:
    rows += O.load_ades(f, a.stations.split(",") if a.stations else None)
drop = set(x for x in a.drop.split(",") if x)
rows = [r for r in rows if r["id"] not in drop]
rows.sort(key=lambda r: r["utc"])
jd, obs = O.observer_bary([r["utc"] for r in rows], [r["stn"] for r in rows])
ra = np.array([r["ra"] for r in rows]); dec = np.array([r["dec"] for r in rows])
sra = np.hypot([r["sig_ra"] for r in rows], a.floor); sde = np.hypot([r["sig_dec"] for r in rows], a.floor)
n = len(rows)


def resid(states):
    pra, pde, _, _ = O.predict(states, jd, obs)
    dra = ((ra[:, None] - pra + 180) % 360 - 180) * np.cos(np.radians(dec))[:, None] * 3600
    dde = (dec[:, None] - pde) * 3600
    return dra, dde  # (n, n_states)


if a.guess:
    x = np.array(json.load(open(a.guess))["state"])
else:
    # initial guess: 38 au along the middle line of sight, velocity from the first/last points at 40/37 au
    def los(k):
        al, de = math.radians(ra[k]), math.radians(dec[k])
        return np.array([math.cos(de) * math.cos(al), math.cos(de) * math.sin(al), math.sin(de)])
    k0 = int(np.argmin(abs(jd - O.EPOCH)))
    p0 = obs[k0] + 38.0 * los(k0)
    v0 = ((obs[-1] + 37.0 * los(n - 1)) - (obs[0] + 40.0 * los(0))) / (jd[-1] - jd[0])
    x = np.r_[p0 - v0 * (jd[k0] - O.EPOCH), v0]

H = np.r_[np.full(3, 1e-5), np.full(3, 1e-8)]
W = np.r_[1 / sra, 1 / sde]
lam = 1e-3
for it in range(60):
    S = np.vstack([x] + [x + np.eye(6)[k] * H[k] for k in range(6)])
    dra, dde = resid(S)
    r0 = np.r_[dra[:, 0], dde[:, 0]] * W
    J = -(np.vstack([dra[:, 1:], dde[:, 1:]]) - np.r_[dra[:, 0], dde[:, 0]][:, None]) * W[:, None] / H[None, :]
    A = J.T @ J
    g = J.T @ r0
    chi0 = r0 @ r0
    while True:
        dx = np.linalg.solve(A + lam * np.diag(np.diag(A)), -g) * -1
        dra1, dde1 = resid(x + dx)
        chi1 = float(np.sum((np.r_[dra1[:, 0], dde1[:, 0]] * W) ** 2))
        if chi1 <= chi0 or lam > 1e8:
            break
        lam *= 10
    if chi1 <= chi0:
        x = x + dx
        lam = max(lam / 10, 1e-9)
    print(f"iter {it}: chi2 {chi1:.4f} |dx| {np.linalg.norm(dx[:3]):.2e} au", flush=True)
    if abs(chi0 - chi1) < 1e-6 * max(chi1, 1) and it > 3:
        break

S = np.vstack([x] + [x + np.eye(6)[k] * H[k] for k in range(6)])
dra, dde = resid(S)
J = -(np.vstack([dra[:, 1:], dde[:, 1:]]) - np.r_[dra[:, 0], dde[:, 0]][:, None]) * W[:, None] / H[None, :]
cov = np.linalg.inv(J.T @ J)
chi2 = float(np.sum((np.r_[dra[:, 0], dde[:, 0]] * W) ** 2))
dof = 2 * n - 6

rng = np.random.default_rng(1)
cl = rng.multivariate_normal(x, cov, 4000)
sun = O.sun_state()
eb = [O.elements(s) for s in cl]
eh = [O.elements(s, O.K2, sun) for s in cl]


def summ(nom, sample):
    return {k: [nom[k], float(np.std([d[k] for d in sample], ddof=1))] for k in nom}


out = dict(n_obs=n, files=a.ades, dropped=sorted(drop), floor=a.floor, epoch_jd_tdb=O.EPOCH, state=x.tolist(),
           cov=cov.tolist(), chi2=chi2, dof=dof, rms_1d=float(np.sqrt(np.mean(np.r_[dra[:, 0], dde[:, 0]] ** 2))),
           arc_days=float(jd[-1] - jd[0]),
           bary=summ(O.elements(x), eb), helio=summ(O.elements(x, O.K2, sun), eh),
           residuals=[dict(id=r["id"], utc=r["utc"], stn=r["stn"], band=r["band"], dra=float(dra[k, 0]), ddec=float(dde[k, 0]),
                           sig_ra=float(sra[k]), sig_dec=float(sde[k])) for k, r in enumerate(rows)])
Path(a.out).write_text(json.dumps(out, indent=1))
print(f"n={n} chi2={chi2:.2f}/{dof} rms1d={out['rms_1d']:.4f}\"")
for k in ("a", "e", "q", "Q", "i", "node", "peri"):
    print(f"  bary {k}: {out['bary'][k][0]:.6f} +- {out['bary'][k][1]:.6f}   helio {out['helio'][k][0]:.6f} +- {out['helio'][k][1]:.6f}")
for r in out["residuals"]:
    print(f"  {r['utc'][:19]} {r['stn']} {r['band']:>2} dra {r['dra']:+.3f} ddec {r['ddec']:+.3f}  (sig {r['sig_ra']:.3f})  {r['id']}")
