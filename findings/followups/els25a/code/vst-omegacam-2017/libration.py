#!/usr/bin/env python3
"""Retrograde 1:-1 co-orbital test with clones: phi* = M - lambda_N + Omega - omega (Morais & Namouni 2013 form for
a retrograde orbit: lambda* - lambda_N - 2 omega*, with lambda* = M + omega - Omega, omega* = omega - Omega).

Clones: N draws from the fit covariance (plus the nominal), barycentric ICRS states at t0 rotated to the J2000
ecliptic. Integrator: REBOUND IAS15 (adaptive, 15th order; the clones pass within ~1 au of Uranus), Sun with the
inner planets' masses added + Jupiter, Saturn, Uranus, Neptune, from t0 back to T_BACK and forward to T_FWD.
(chk_rev.py: IAS15 integrated 30 kyr back and forward again returns to 4e-7 au; TRACE, dt = 10 or 50 d, does not.) Elements of the clones and of Neptune are barycentric (heliocentric elements give the same phi* to <1 deg).
Tests on phi* (co-orbital = phi* does not circulate; librating = inside a libration half-cycle): see analyse().

python libration.py FIT.json OUT.json [n_clones] [t_back_kyr] [t_fwd_kyr]   (writes OUT.json and OUT.npz)
python libration.py analyse RUN.npz OUT.json
"""
import json, math, sys, time
from pathlib import Path
import numpy as np
import rebound
sys.path.insert(0, str(Path(__file__).resolve().parent))
import orbit as O

W_KYR = 60.0      # longest accepted half-cycle (kyr)
OUT_YR = 100.0
import os
INTEGRATOR = os.environ.get("LIB_INTEGRATOR", "ias15")   # IAS15 (adaptive); TRACE failed the backward test
DT_DAYS = float(os.environ.get("LIB_DT", "50"))


def main(fit_json, out, n=100, tb=200.0, tf=200.0):
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    F = json.loads(Path(fit_json).read_text())
    st, cov, t0 = np.array(F["state"]), np.array(F["cov"]), F["t0_tdb_jd"]
    rng = np.random.default_rng(136)
    S = np.vstack([st, rng.multivariate_normal(st, cov, n)])
    ps = O.planet_states(t0)
    R = O.R_EQ2EC
    res = {}
    for direction, T in (("back", -tb), ("fwd", tf)):
        sim = rebound.Simulation()
        sim.G = O.GM_SUN
        m_in = sum(O.MRAT[k] for k in ("mercury", "venus", "earth", "mars"))
        # Sun + inner planets as one body at the inner system's barycentre
        pin = [np.array(ps[0][0]) * 1.0] + [np.array(ps[1 + i][0]) * O.MRAT[k] for i, k in enumerate(O.PLANETS[:4])]
        vin = [np.array(ps[0][1]) * 1.0] + [np.array(ps[1 + i][1]) * O.MRAT[k] for i, k in enumerate(O.PLANETS[:4])]
        M0 = 1 + m_in
        p0, v0 = R @ (sum(pin) / M0), R @ (sum(vin) / M0)
        sim.add(m=M0, x=p0[0], y=p0[1], z=p0[2], vx=v0[0], vy=v0[1], vz=v0[2])
        for k in ("jupiter", "saturn", "uranus", "neptune"):
            i = O.PLANETS.index(k)
            p, v = R @ ps[1 + i][0], R @ ps[1 + i][1]
            sim.add(m=O.MRAT[k], x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
        sim.N_active = sim.N
        sim.testparticle_type = 0
        for s in S:
            p, v = R @ s[:3], R @ s[3:]
            sim.add(x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
        sim.integrator = INTEGRATOR
        sim.dt = DT_DAYS * (1 if T > 0 else -1)
        sim.exit_max_distance = 1000.0
        sim.move_to_com()
        nout = int(abs(T) * 1000 / OUT_YR)
        times = np.linspace(0, T * 1000 * 365.25, nout + 1)[1:]
        phi = np.full((nout, len(S)), np.nan)
        a = np.full((nout, len(S)), np.nan)
        tt = time.time()
        com = sim.com()
        for k, t in enumerate(times):
            try:
                sim.integrate(t, exact_finish_time=0)
            except rebound.Escape:
                pass
            com = sim.com()
            on = sim.particles[4].orbit(primary=com)
            lamN = on.l
            for j in range(len(S)):
                try:
                    o = sim.particles[5 + j].orbit(primary=com)
                except Exception:
                    continue
                a[k, j] = o.a
                phi[k, j] = math.degrees(o.M - lamN + o.Omega - o.omega) % 360
        print(direction, f"{time.time() - tt:.0f} s", flush=True)
        res[direction] = dict(t_kyr=(times / 365.25 / 1000).tolist(), phi=phi, a=a)
    # combine: time from -tb to +tf
    t = np.r_[np.array(res["back"]["t_kyr"])[::-1], 0.0, res["fwd"]["t_kyr"]]
    phi = np.vstack([res["back"]["phi"][::-1], np.full((1, len(S)), np.nan), res["fwd"]["phi"]])
    a = np.vstack([res["back"]["a"][::-1], np.full((1, len(S)), np.nan), res["fwd"]["a"]])
    np.savez_compressed(Path(out).with_suffix(".npz"), t=t, phi=phi, a=a)
    analyse(t, phi, a, out, dict(fit=fit_json, n_clones=len(S), t_back_kyr=tb, t_fwd_kyr=tf, dt_days=DT_DAYS,
                                 integrator=INTEGRATOR.upper()))


def episode(flag, grid, i0):
    """Start and end (kyr) of the contiguous run of True containing grid index i0, or None."""
    if not flag[i0]:
        return None
    lo, hi = i0, i0
    while lo > 0 and flag[lo - 1]:
        lo -= 1
    while hi < len(grid) - 1 and flag[hi + 1]:
        hi += 1
    return float(grid[lo]), float(grid[hi])


def analyse(t, phi, a, out, meta):
    """Two tests on phi*, sampled every 100 yr, unwrapped and smoothed with a 2-kyr running mean (removes the
    short-period terms):
    co-orbital at t: smoothed phi* moves by < 360 deg within the 20 kyr centred on t, i.e. phi* does not circulate
      (a circulating orbit just outside the zone, |a - a_N| ~ 0.4 au, sweeps 360 deg in ~7 kyr);
    librating at t: t lies between two consecutive turning points of smoothed phi* that are 20-360 deg and
      < W_KYR apart (a libration half-cycle); centre and amplitude from those two turning points."""
    good = np.isfinite(t)
    tg = t[good]
    tb, tf = -tg.min(), tg.max()
    grid = np.arange(-np.floor(tb) + 10, np.floor(tf) - 10 + 1e-9, 1.0)
    n = phi.shape[1]
    lib = np.zeros((len(grid), n), bool)
    coo = np.zeros((len(grid), n), bool)
    cen = np.full((len(grid), n), np.nan)
    amp = np.full((len(grid), n), np.nan)
    k_s = int(round(2.0 / (OUT_YR / 1000)))
    for j in range(n):
        p = phi[good, j]
        ok = np.isfinite(p)
        if ok.sum() < 0.9 * len(p):          # lost (escaped) clone
            continue
        p = np.interp(tg, tg[ok], p[ok])
        un = np.degrees(np.unwrap(np.radians(p)))
        sm = np.convolve(un, np.ones(k_s) / k_s, mode="same")
        for g, tc in enumerate(grid):
            m = (tg >= tc - 10) & (tg <= tc + 10)
            coo[g, j] = np.ptp(sm[m]) < 360
        dd = np.sign(np.diff(sm))
        tp = np.nonzero(dd[1:] * dd[:-1] < 0)[0] + 1
        tp = tp[(tp > k_s) & (tp < len(sm) - k_s)]
        for i1, i2 in zip(tp[:-1], tp[1:]):
            if 20 < abs(sm[i2] - sm[i1]) < 360 and tg[i2] - tg[i1] < W_KYR:
                m = (grid >= tg[i1]) & (grid <= tg[i2])
                lib[m, j] = True
                hi_, lo_ = max(sm[i1], sm[i2]), min(sm[i1], sm[i2])
                cen[m, j] = ((hi_ + lo_) / 2) % 360
                amp[m, j] = (hi_ - lo_) / 2
    i0 = int(np.argmin(np.abs(grid)))
    ep = [episode(coo[:, j], grid, i0) for j in range(n)]
    st = [e[0] for e in ep if e]
    en = [e[1] for e in ep if e]
    q = lambda v: [float(np.percentile(v, 25)), float(np.median(v)), float(np.percentile(v, 75))] if v else None
    at = lambda F: {f"{tc:+.0f}": float(F[g].mean()) for g, tc in enumerate(grid) if tc % 50 == 0}
    lib_ep = episode(lib[:, 0], grid, i0)
    res = dict(meta, n_clones=n, criteria=" ".join(analyse.__doc__.split()), n_lost=int(sum(1 for j in range(n) if not coo[:, j].any() and not lib[:, j].any())),
               coorbital_now=float(coo[i0].mean()), librating_now=float(lib[i0].mean()),
               centre_now_deg=q(list(cen[i0][np.isfinite(cen[i0])])), amp_now_deg=q(list(amp[i0][np.isfinite(amp[i0])])),
               nominal_halfcycle_kyr=lib_ep,
               coorbital_episode_start_kyr_q25_50_75=q(st), coorbital_episode_end_kyr_q25_50_75=q(en),
               n_episode_open_at_start=int(sum(1 for x in st if x <= grid[0])), n_episode_open_at_end=int(sum(1 for x in en if x >= grid[-1])),
               nominal_episode_kyr=ep[0], coorbital_frac_at=at(coo), librating_frac_at=at(lib),
               a_range_au=[float(np.nanmin(a)), float(np.nanmax(a))])
    ks = np.nonzero(good)[0][::5]                     # every 500 yr: nominal + 20 clones, for the figure
    res["series"] = dict(t_kyr=[round(float(x), 2) for x in t[ks]],
                         phi_deg=[[None if not np.isfinite(v) else round(float(v), 1) for v in phi[ks, j]] for j in range(min(n, 21))],
                         a_au=[None if not np.isfinite(v) else round(float(v), 4) for v in a[ks, 0]])
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "series"}, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "analyse":           # python libration.py analyse RUN.npz OUT.json  (re-analyse a saved run)
        d = np.load(sys.argv[2])
        analyse(d["t"], d["phi"], d["a"], sys.argv[3], dict(source=Path(sys.argv[2]).name))
    else:
        main(sys.argv[1], sys.argv[2], *(int(x) if i == 0 else float(x) for i, x in enumerate(sys.argv[3:])))
