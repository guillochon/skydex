"""Barycentric N-body orbit fit for a distant TNO from topocentric astrometry.

Model: REBOUND IAS15, Sun + 8 planets (Moon folded into the Earth) as massive bodies, initial
conditions from the astropy built-in ephemeris (ERFA) at t0; the TNO and its finite-difference
copies are test particles. Observer = Earth barycentre (astropy built-in) + site (MPC parallax
constants) in GCRS via astropy EarthLocation. Light time iterated. Positions are astrometric
(ICRS / Gaia-tied star catalogues), so no aberration or deflection is applied (< 0.01" at 60 au
apart from annual aberration, which is absorbed by the astrometric reduction).
"""
import math
import numpy as np
import rebound
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel, get_body_barycentric
import astropy.units as u
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "warn"

C_AU_DAY = 173.1446326846693
AU_KM = 149597870.7
# GM in au^3/d^2 (DE440); Earth includes the Moon
K2 = 0.01720209895 ** 2
GM = {"sun": 2.9591220828411956e-04,
      "mercury": 4.9124804503647e-11, "venus": 7.2434524861627e-10, "earth": 8.997011390199871e-10,
      "mars": 9.549535105779258e-11, "jupiter": 2.825345909524226e-07, "saturn": 8.459715185680659e-08,
      "uranus": 1.292024916781969e-08, "neptune": 1.524358900784276e-08}
BODIES = ["sun", "mercury", "venus", "earth", "mars", "jupiter", "saturn", "uranus", "neptune"]
SITES = {  # longitude E (deg), rho cos phi, rho sin phi  (MPC ObsCodes)
    "W84": (289.19358, 0.865572, -0.499793), "X05": (289.25058, 0.864981, -0.500958),
    "645": (254.17942, 0.841945, +0.538563), "F51": (203.74409, 0.936241, +0.351543),
    "568": (204.5278, 0.94171, +0.33725), "309": (289.59569, 0.909943, -0.414336),
    "695": (248.40533, 0.849504, +0.526425), "807": (289.1941, 0.86560, -0.49980),
    "809": (289.26626, 0.873440, -0.486052), "I11": (289.26345, 0.865020, -0.500901),
    "950": (342.1176, 0.87764, +0.47847), "500": None,
}


def bary_body(name, t_tdb):
    """Barycentric pos (au) and vel (au/d) of a body (Earth+Moon barycentre for 'earth')."""
    if name == "earth":
        p, v = get_body_barycentric_posvel("earth-moon-barycenter", t_tdb, ephemeris="builtin")
    else:
        p, v = get_body_barycentric_posvel(name, t_tdb, ephemeris="builtin")
    return (np.array([p.x.to_value(u.au), p.y.to_value(u.au), p.z.to_value(u.au)]),
            np.array([v.x.to_value(u.au / u.d), v.y.to_value(u.au / u.d), v.z.to_value(u.au / u.d)]))


def observer_bary(t_utc, code):
    """Barycentric ICRS position (au) of an MPC site at astropy Time(s) t_utc (array)."""
    e = get_body_barycentric("earth", t_utc.tdb, ephemeris="builtin")
    E = np.stack([e.x.to_value(u.au), e.y.to_value(u.au), e.z.to_value(u.au)], -1)
    s = SITES[code]
    if s is None:
        return E
    lon, rc, rs = s
    R = 6378.137
    loc = EarthLocation.from_geocentric(rc * R * math.cos(math.radians(lon)), rc * R * math.sin(math.radians(lon)),
                                        rs * R, unit=u.km)
    g, _ = loc.get_gcrs_posvel(t_utc)
    G = np.stack([g.x.to_value(u.au), g.y.to_value(u.au), g.z.to_value(u.au)], -1)
    return E + G


def make_sim(t0_tdb_jd):
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    t = Time(t0_tdb_jd, format="jd", scale="tdb")
    for b in BODIES:
        p, v = bary_body(b, t)
        sim.add(m=GM[b], x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = len(BODIES)
    sim.testparticle_type = 0
    sim.t = t0_tdb_jd
    return sim


def propagate(states, t0, times):
    """states (k,6) barycentric at t0 (TDB JD). Returns positions and velocities (len(times), k, 3) at times (TDB JD)."""
    states = np.atleast_2d(states)
    times = np.asarray(times, float)
    X = np.zeros((len(times), len(states), 3))
    V = np.zeros_like(X)
    order = np.argsort(times)
    back = [i for i in order[::-1] if times[i] < t0]
    fwd = [i for i in order if times[i] >= t0]
    for idx in (back, fwd):
        if not idx:
            continue
        sim = make_sim(t0)
        for s in states:
            sim.add(x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
        for i in idx:
            sim.integrate(times[i], exact_finish_time=1)
            for j in range(len(states)):
                p = sim.particles[len(BODIES) + j]
                X[i, j] = p.xyz
                V[i, j] = p.vxyz
    return X, V


def predict(states, t0, t_utc, obs_xyz):
    """Astrometric unit vectors (n_obs, k, 3) and distances, light time iterated (first-order)."""
    tdb = t_utc.tdb.jd
    X, V = propagate(states, t0, tdb)
    d = X - obs_xyz[:, None, :]
    tau = np.linalg.norm(d[:, :1], axis=-1, keepdims=True) / C_AU_DAY  # nominal light time, (n,1,1)
    X2, V2 = propagate(states, t0, tdb - tau[:, 0, 0])
    for _ in range(2):
        d = X2 - obs_xyz[:, None, :]
        tau2 = np.linalg.norm(d[:, :1], axis=-1, keepdims=True) / C_AU_DAY
        X2 = X2 - V2 * (tau2 - tau)
        tau = tau2
    d = X2 - obs_xyz[:, None, :]
    r = np.linalg.norm(d, axis=-1, keepdims=True)
    return d / r, r[..., 0], X2


def radec(uvec):
    ra = np.degrees(np.arctan2(uvec[..., 1], uvec[..., 0])) % 360
    dec = np.degrees(np.arcsin(np.clip(uvec[..., 2], -1, 1)))
    return ra, dec


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def tangent_offsets(ra, dec, ra0, dec0):
    """(ra,dec) - (ra0,dec0) in arcsec, East and North, gnomonic about (ra0,dec0)."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    cd = np.sin(dec) * np.sin(dec0) + np.cos(dec) * np.cos(dec0) * np.cos(ra - ra0)
    xi = np.cos(dec) * np.sin(ra - ra0) / cd
    eta = (np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)) / cd
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def residuals(state, t0, t_utc, obs_xyz, ra, dec):
    uv, _, _ = predict(state[None], t0, t_utc, obs_xyz)
    pra, pdec = radec(uv[:, 0])
    return tangent_offsets(ra, dec, pra, pdec)


def fit(state0, t0, t_utc, obs_xyz, ra, dec, sig, iters=8, verbose=True):
    """Gauss-Newton with finite-difference Jacobian. sig: per-point arcsec (n,) or (n,2) for RA*cos, Dec."""
    sig = np.asarray(sig, float)
    if sig.ndim == 1:
        sig = np.stack([sig, sig], -1)
    st = np.array(state0, float)
    steps = np.r_[np.full(3, 1e-6), np.full(3, 1e-8)]
    for it in range(iters):
        sts = [st] + [st + np.eye(6)[k] * steps[k] for k in range(6)]
        uv, _, _ = predict(np.array(sts), t0, t_utc, obs_xyz)
        pra, pdec = radec(uv)
        e0, n0 = tangent_offsets(ra, dec, pra[:, 0], pdec[:, 0])
        r0 = np.r_[e0 / sig[:, 0], n0 / sig[:, 1]]
        J = np.zeros((len(r0), 6))
        for k in range(6):
            ek, nk = tangent_offsets(ra, dec, pra[:, k + 1], pdec[:, k + 1])
            J[:, k] = (np.r_[ek / sig[:, 0], nk / sig[:, 1]] - r0) / steps[k]
        dx, *_ = np.linalg.lstsq(J, -r0, rcond=None)
        st = st + dx
        chi2 = float(r0 @ r0)
        if verbose:
            print(f"  iter {it}: chi2 {chi2:.3f}  |dx| pos {np.linalg.norm(dx[:3]):.2e} vel {np.linalg.norm(dx[3:]):.2e}")
        if np.linalg.norm(dx[:3]) < 1e-11 and it > 1:
            break
    cov = np.linalg.inv(J.T @ J)
    e, n = residuals(st, t0, t_utc, obs_xyz, ra, dec)
    chi2 = float(np.sum((e / sig[:, 0]) ** 2 + (n / sig[:, 1]) ** 2))
    return st, cov, e, n, chi2


def helio_elements(st, t0):
    """Barycentric and heliocentric osculating elements (ecliptic J2000) of a barycentric state at t0 TDB."""
    t = Time(t0, format="jd", scale="tdb")
    eps = math.radians(23.43927944)
    R = np.array([[1, 0, 0], [0, math.cos(eps), math.sin(eps)], [0, -math.sin(eps), math.cos(eps)]])
    out = {}
    msum = sum(GM.values())
    for frame in ("bary", "helio"):
        if frame == "helio":
            ps, vs = bary_body("sun", t)
            r, v, mu = st[:3] - ps, st[3:] - vs, GM["sun"]
        else:
            r, v, mu = st[:3].copy(), st[3:].copy(), msum
        r, v = R @ r, R @ v
        h = np.cross(r, v)
        rn = np.linalg.norm(r)
        ev = np.cross(v, h) / mu - r / rn
        a = 1 / (2 / rn - v @ v / mu)
        e = np.linalg.norm(ev)
        inc = math.degrees(math.acos(h[2] / np.linalg.norm(h)))
        node = math.degrees(math.atan2(h[0], -h[1])) % 360
        nvec = np.array([-h[1], h[0], 0.0])
        peri = math.degrees(math.acos(np.clip(nvec @ ev / (np.linalg.norm(nvec) * e), -1, 1)))
        if ev[2] < 0:
            peri = 360 - peri
        out[frame] = dict(a=a, e=e, i=inc, node=node, peri=peri, q=a * (1 - e), Q=a * (1 + e), r=rn,
                          rdot=float(r @ v / rn))
    return out
