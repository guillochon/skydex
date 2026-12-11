#!/usr/bin/env python3
"""N-body orbit fit for ELS25A from ADES PSV astrometry (W84 DECam + X05 Rubin).

Model: barycentric ICRS state at t0 (TDB) of a test particle, integrated with REBOUND IAS15 among the Sun and
8 planets (initial states and masses from astropy's built-in ephemeris / IAU values at t0). Observer = topocentric
site (astropy EarthLocation GCRS position) + Earth barycentre (astropy built-in, ERFA epv00). Light time iterated.
Astrometric places (no aberration), compared with the star-calibrated (Gaia DR3) positions.

Library module: load_obs, Model, fit, elements, plus a command line:
    python orbit.py fit OUT.json [psv ...]       fit and write state, covariance, residuals, elements with MC errors
"""
import json, math, sys
from pathlib import Path

import numpy as np
import rebound
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel, get_body_barycentric
import astropy.units as u

C_AU_DAY = 173.1446326846693
AS = 206264.806247
GM_SUN = 2.959122082855911e-4
# GM ratios (planet / Sun), IAU 2015 / DE440 nominal; Earth includes the Moon
MRAT = dict(mercury=1 / 6023600.0, venus=1 / 408523.719, earth=1 / 328900.56, mars=1 / 3098703.59,
            jupiter=1 / 1047.348644, saturn=1 / 3497.9018, uranus=1 / 22902.944, neptune=1 / 19412.237)
PLANETS = list(MRAT)
SITES = {"W84": EarthLocation.from_geodetic(-70.81489 * u.deg, -30.16606 * u.deg, 2215 * u.m),
         "X05": EarthLocation.from_geodetic(-70.749417 * u.deg, -30.244639 * u.deg, 2663 * u.m),
         "309": EarthLocation.from_geodetic(-70.4040 * u.deg, -24.6270 * u.deg, 2635 * u.m),   # ESO Paranal (VST)
         "568": EarthLocation.from_geodetic(-155.4681 * u.deg, 19.8261 * u.deg, 4215 * u.m),   # Mauna Kea (CFHT)
         "500": None}
EPS = math.radians(23.4392911)
R_EQ2EC = np.array([[1, 0, 0], [0, math.cos(EPS), math.sin(EPS)], [0, -math.sin(EPS), math.cos(EPS)]])
T0_TDB_JD = 2460671.29034   # same epoch as the finding page


def parse_psv(path):
    rows, hdr = [], None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("permID"):
            hdr = [c.strip() for c in line.split("|")]
            continue
        if hdr is None or not line.strip() or line.startswith(("#", "!")):
            continue
        rows.append(dict(zip(hdr, [c.strip() for c in line.split("|")])))
    return rows


def observer_bary(t, stn):
    """Barycentric ICRS position (au) of the observing site at astropy Time(s) t (array)."""
    e = get_body_barycentric("earth", t, ephemeris="builtin")
    eb = np.stack([e.x.to_value(u.au), e.y.to_value(u.au), e.z.to_value(u.au)], -1)
    if SITES.get(stn) is None:
        return eb
    g, _ = SITES[stn].get_gcrs_posvel(t)
    gp = np.stack([g.x.to_value(u.au), g.y.to_value(u.au), g.z.to_value(u.au)], -1)
    return eb + gp


def load_obs(paths):
    rows = []
    for p in paths:
        rows += parse_psv(p)
    rows.sort(key=lambda r: r["obsTime"])
    t = Time([r["obsTime"].rstrip("Z") for r in rows], scale="utc")
    stn = [r["stn"] for r in rows]
    obs = np.zeros((len(rows), 3))
    for s in set(stn):
        m = np.array([x == s for x in stn])
        obs[m] = observer_bary(t[m], s)
    return dict(rows=rows, t=t, tdb=t.tdb.jd, stn=np.array(stn), obs=obs,
                ra=np.array([float(r["ra"]) for r in rows]), dec=np.array([float(r["dec"]) for r in rows]),
                sra=np.array([float(r["rmsRA"]) for r in rows]), sdec=np.array([float(r["rmsDec"]) for r in rows]))


def planet_states(jd_tdb):
    t = Time(jd_tdb, format="jd", scale="tdb")
    out = []
    for name in ["sun"] + PLANETS:
        p, v = get_body_barycentric_posvel(name, t, ephemeris="builtin")
        out.append((p.xyz.to_value(u.au), v.xyz.to_value(u.au / u.day)))
    return out


_PS = {}


def make_sim(states, t0=T0_TDB_JD, integrator="ias15"):
    """Sim with Sun + 8 planets at t0 and test particles with barycentric ICRS states (n, 6)."""
    if t0 not in _PS:
        _PS[t0] = planet_states(t0)
    sim = rebound.Simulation()
    sim.G = GM_SUN   # units: au, day, M_sun
    sim.t = t0
    for k, (p, v) in enumerate(_PS[t0]):
        m = 1.0 if k == 0 else MRAT[PLANETS[k - 1]]
        sim.add(m=m, x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = sim.N
    sim.testparticle_type = 0
    for s in np.atleast_2d(states):
        sim.add(x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
    sim.integrator = integrator
    return sim


def propagate(states, times_tdb, t0=T0_TDB_JD):
    """Barycentric positions and velocities (n_times, n_particles, 6) at the given TDB JDs."""
    states = np.atleast_2d(states)
    times_tdb = np.asarray(times_tdb, float)
    out = np.zeros((len(times_tdb), len(states), 6))
    np0 = 9
    for sel in (times_tdb < t0, times_tdb >= t0):
        idx = np.where(sel)[0]
        if not len(idx):
            continue
        order = idx[np.argsort(times_tdb[idx])]
        if times_tdb[idx].max() < t0:
            order = order[::-1]
        sim = make_sim(states, t0)
        for k in order:
            sim.integrate(float(times_tdb[k]), exact_finish_time=1)
            for j in range(len(states)):
                p = sim.particles[np0 + j]
                out[k, j] = (p.x, p.y, p.z, p.vx, p.vy, p.vz)
    return out


def radec_of(pv, obs):
    """Astrometric RA, Dec (deg) of particles (n_t, n_p, 6) seen from obs (n_t, 3); light time iterated linearly."""
    x, v = pv[..., :3], pv[..., 3:]
    tau = np.linalg.norm(x - obs[:, None], axis=-1) / C_AU_DAY
    for _ in range(3):
        xr = x - v * tau[..., None]
        tau = np.linalg.norm(xr - obs[:, None], axis=-1) / C_AU_DAY
    xr = x - v * tau[..., None]
    d = xr - obs[:, None]
    dist = np.linalg.norm(d, axis=-1)
    ra = np.degrees(np.arctan2(d[..., 1], d[..., 0])) % 360
    dec = np.degrees(np.arcsin(d[..., 2] / dist))
    return ra, dec, dist, xr


def offsets(ra, dec, ra0, dec0):
    """Tangent-plane offsets (arcsec, E and N) of (ra, dec) from (ra0, dec0)."""
    dra = ((ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(dec0)) * 3600
    return dra, (dec - dec0) * 3600


def residuals(state, O, t0=T0_TDB_JD):
    pv = propagate(state, O["tdb"], t0)
    ra, dec, _, _ = radec_of(pv, O["obs"])
    return offsets(O["ra"], O["dec"], ra[:, 0], dec[:, 0])


def fit(O, state0, t0=T0_TDB_JD, iters=8, mask=None):
    """Gauss-Newton with a finite-difference Jacobian (all 7 particles in one integration)."""
    st = np.array(state0, float)
    m = np.ones(len(O["ra"]), bool) if mask is None else mask
    w = np.r_[1 / O["sra"][m], 1 / O["sdec"][m]]
    h = np.r_[np.full(3, 1e-7), np.full(3, 1e-10)]
    for it in range(iters):
        sts = np.vstack([st] + [st + np.eye(6)[k] * h[k] for k in range(6)])
        pv = propagate(sts, O["tdb"][m], t0)
        ra, dec, _, _ = radec_of(pv, O["obs"][m])
        cols = []
        for j in range(7):
            e, n = offsets(O["ra"][m], O["dec"][m], ra[:, j], dec[:, j])
            cols.append(np.r_[e, n] * w)
        r0 = cols[0]
        J = np.stack([-(cols[k + 1] - r0) / h[k] for k in range(6)], 1)
        # r(st+dx) ~ r0 - J dx  (J = -dr/dx), so solve J dx = r0
        dx, *_ = np.linalg.lstsq(J, r0, rcond=None)
        st = st + dx
        if np.all(np.abs(dx / h) < 1e-3):
            break
    cov = np.linalg.inv(J.T @ J)
    e, n = residuals(st, O, t0)
    chi2 = float(np.sum((e[m] / O["sra"][m]) ** 2 + (n[m] / O["sdec"][m]) ** 2))
    return dict(state=st, cov=cov, res_e=e, res_n=n, chi2=chi2, dof=int(2 * m.sum() - 6), iters=it + 1)


def elements(state, jd_tdb=T0_TDB_JD, frame="bary"):
    """Ecliptic J2000 osculating elements; frame 'bary' (GM = Sun + planets) or 'helio'."""
    s = np.array(state, float)
    if frame == "helio":
        p, v = get_body_barycentric_posvel("sun", Time(jd_tdb, format="jd", scale="tdb"), ephemeris="builtin")
        s = s - np.r_[p.xyz.to_value(u.au), v.xyz.to_value(u.au / u.day)]
        mu = GM_SUN
    else:
        mu = GM_SUN * (1 + sum(MRAT.values()))
    r, v = R_EQ2EC @ s[:3], R_EQ2EC @ s[3:]
    rn = np.linalg.norm(r)
    h = np.cross(r, v)
    ev = np.cross(v, h) / mu - r / rn
    e = np.linalg.norm(ev)
    a = 1 / (2 / rn - v @ v / mu)
    i = math.degrees(math.acos(h[2] / np.linalg.norm(h)))
    nvec = np.array([-h[1], h[0], 0.0])
    Om = math.degrees(math.atan2(nvec[1], nvec[0])) % 360
    om = math.degrees(math.acos(np.clip(nvec @ ev / (np.linalg.norm(nvec) * e), -1, 1)))
    if ev[2] < 0:
        om = 360 - om
    nu = math.degrees(math.acos(np.clip(ev @ r / (e * rn), -1, 1)))
    if r @ v < 0:
        nu = 360 - nu
    E = 2 * math.atan(math.sqrt((1 - e) / (1 + e)) * math.tan(math.radians(nu) / 2))
    M = math.degrees(E - e * math.sin(E)) % 360
    return dict(a=a, e=e, i=i, q=a * (1 - e), Q=a * (1 + e), Omega=Om, omega=om, M=M,
                P_yr=2 * math.pi * math.sqrt(a ** 3 / mu) / 365.25)


def state_from_elements(a, e, i, Om, om, M, frame_mu=None):
    mu = frame_mu or GM_SUN * (1 + sum(MRAT.values()))
    M = math.radians(M)
    E = M
    for _ in range(50):
        E = E - (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))
    p = a * (1 - e * e)
    rr = p / (1 + e * math.cos(nu))
    r_pf = np.array([rr * math.cos(nu), rr * math.sin(nu), 0])
    v_pf = math.sqrt(mu / p) * np.array([-math.sin(nu), e + math.cos(nu), 0])
    i, Om, om = map(math.radians, (i, Om, om))
    co, so, cO, sO, ci, si = math.cos(om), math.sin(om), math.cos(Om), math.sin(Om), math.cos(i), math.sin(i)
    R = np.array([[cO * co - sO * so * ci, -cO * so - sO * co * ci, sO * si],
                  [sO * co + cO * so * ci, -sO * so + cO * co * ci, -cO * si],
                  [so * si, co * si, ci]])
    return np.r_[R_EQ2EC.T @ (R @ r_pf), R_EQ2EC.T @ (R @ v_pf)]


def mc_elements(state, cov, n=1000, seed=1):
    rng = np.random.default_rng(seed)
    d = rng.multivariate_normal(state, cov, n)
    keys = ["a", "e", "i", "q", "Q", "Omega", "omega", "M", "P_yr"]
    E = np.array([[elements(s)[k] for k in keys] for s in d])
    return {k: float(np.std(E[:, j])) for j, k in enumerate(keys)}


PAGE_BARY = dict(a=29.94707, e=0.336474, i=136.31965, Om=250.47603, om=343.002, M=313.972)


def cmd_fit(out, paths, since=None):
    O = load_obs(paths)
    if since:      # keep only observations at or after this ISO date (e.g. a fit without the 2014-2018 DES points)
        keep = np.array([r["obsTime"] >= since for r in O["rows"]])
        O = dict(O, rows=[r for r, k in zip(O["rows"], keep) if k], **{k: O[k][keep] for k in ("tdb", "stn", "obs", "ra", "dec", "sra", "sdec")})
        O["t"] = None
    st0 = state_from_elements(**PAGE_BARY)
    F = fit(O, st0)
    F2 = fit(O, F["state"])
    el = elements(F2["state"])
    sig = mc_elements(F2["state"], F2["cov"])
    res = dict(n_obs=len(O["ra"]), stations={s: int((O["stn"] == s).sum()) for s in set(O["stn"])},
               arc_days=float(O["tdb"].max() - O["tdb"].min()), t0_tdb_jd=T0_TDB_JD,
               chi2=F2["chi2"], dof=F2["dof"], rms_1d=float(np.sqrt(np.mean(np.r_[F2["res_e"], F2["res_n"]] ** 2))),
               state=F2["state"].tolist(), cov=F2["cov"].tolist(), elements_bary=el, sigma_bary=sig,
               elements_helio=elements(F2["state"], frame="helio"),
               residuals=[dict(t=r["obsTime"], stn=r["stn"], dE=round(float(a), 3), dN=round(float(b), 3))
                          for r, a, b in zip(O["rows"], F2["res_e"], F2["res_n"])])
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ("n_obs", "stations", "arc_days", "chi2", "dof", "rms_1d", "elements_bary", "sigma_bary")}, indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "fit":
        cmd_fit(sys.argv[2], sys.argv[3:])
    elif sys.argv[1] == "fitsince":
        cmd_fit(sys.argv[2], sys.argv[4:], since=sys.argv[3])
