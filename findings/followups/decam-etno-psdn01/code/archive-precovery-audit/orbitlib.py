"""Independent N-body orbit fit for PSDN01 (REBOUND IAS15, Sun + 8 planets from JPL DE440s, topocentric observers).

State: barycentric ICRF (equatorial) position (au) and velocity (au/d) at EPOCH (TDB).
Times: UTC from the ADES file -> TDB. Observer: Earth (DE440s) + site GCRS position from astropy.
Light time: iterated, with a linear back-step (error < 1e-8 au).
"""
import math
from pathlib import Path

import numpy as np
import rebound
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric, get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time

solar_system_ephemeris.set("de440s")
C_AU_DAY = 173.1446326846693
K2 = 0.01720209895 ** 2
BODIES = [("sun", 1.0), ("mercury", 1 / 6023600.0), ("venus", 1 / 408523.71), ("earth", 1 / 328900.56),
          ("mars", 1 / 3098708.0), ("jupiter", 1 / 1047.3486), ("saturn", 1 / 3497.898),
          ("uranus", 1 / 22902.98), ("neptune", 1 / 19412.24)]
MU_BARY = K2 * sum(m for _, m in BODIES)
EPOCH = 2460000.5  # JD TDB (2023-02-25.0)
EPS = math.radians(23.4392911)
R_EQ2ECL = np.array([[1, 0, 0], [0, math.cos(EPS), math.sin(EPS)], [0, -math.sin(EPS), math.cos(EPS)]])
SITES = {"W84": EarthLocation.from_geodetic(-70.80653 * u.deg, -30.16967 * u.deg, 2207 * u.m),
         "F51": EarthLocation.from_geodetic(-156.2569 * u.deg, 20.7083 * u.deg, 3055 * u.m),
         "500": None}


def load_ades(path, stn_filter=None):
    rows = []
    hdr = None
    for ln in Path(path).read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith(("#", "!")):
            continue
        p = [x.strip() for x in ln.split("|")]
        if p[0] in ("trkSub", "permID", "provID"):
            hdr = p
            continue
        d = dict(zip(hdr, p))
        if stn_filter and d["stn"] not in stn_filter:
            continue
        rows.append(dict(id=d.get("obsSubID", ""), stn=d["stn"], utc=d["obsTime"].rstrip("Z"), ra=float(d["ra"]),
                         dec=float(d["dec"]), sig_ra=float(d["rmsRA"]), sig_dec=float(d["rmsDec"]),
                         mag=float(d["mag"]) if d.get("mag") else np.nan, band=d.get("band", "")))
    return rows


def observer_bary(utc_list, stn_list):
    t = Time(utc_list, scale="utc")
    e = get_body_barycentric("earth", t.tdb).xyz.to_value(u.au).T
    out = e.copy()
    for k, s in enumerate(stn_list):
        loc = SITES[s]
        if loc is not None:
            out[k] += loc.get_gcrs_posvel(t[k])[0].xyz.to_value(u.au)
    return t.tdb.jd, out


_PLANET_CACHE = {}


def planets_at(jd_tdb):
    if jd_tdb not in _PLANET_CACHE:
        t = Time(jd_tdb, format="jd", scale="tdb")
        pv = []
        for name, m in BODIES:
            p, v = get_body_barycentric_posvel(name, t)
            pv.append((m * K2, p.xyz.to_value(u.au), v.xyz.to_value(u.au / u.d)))
        _PLANET_CACHE[jd_tdb] = pv
    return _PLANET_CACHE[jd_tdb]


def make_sim(states, t0=EPOCH):
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    sim.t = t0
    for gm, p, v in planets_at(t0):
        sim.add(m=gm, x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = len(BODIES)
    sim.testparticle_type = 0
    for s in np.atleast_2d(states):
        sim.add(m=0.0, x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
    return sim


def integrate_to(states, times, t0=EPOCH):
    """Positions and velocities (n_times, n_states, 6) of test particles at TDB times (any order)."""
    states = np.atleast_2d(states)
    times = np.asarray(times, float)
    out = np.zeros((len(times), len(states), 6))
    nb = len(BODIES)
    for sgn in (-1, 1):
        idx = np.where((times - t0) * sgn >= 0)[0] if sgn == 1 else np.where(times < t0)[0]
        if len(idx) == 0:
            continue
        order = idx[np.argsort(sgn * (times[idx] - t0))]
        sim = make_sim(states, t0)
        if sgn < 0:
            sim.dt = -1.0
        xyz = np.zeros((sim.N, 3)); vxyz = np.zeros((sim.N, 3))
        for k in order:
            sim.integrate(float(times[k]), exact_finish_time=1)
            sim.serialize_particle_data(xyz=xyz, vxvyvz=vxyz)
            out[k, :, :3] = xyz[nb:]
            out[k, :, 3:] = vxyz[nb:]
    return out


def radec_from(pv, obs):
    """pv (n_times, n_states, 6), obs (n_times, 3) -> RA, Dec in deg (n_times, n_states), and Delta."""
    r = pv[..., :3]
    v = pv[..., 3:]
    d = r - obs[:, None, :]
    for _ in range(3):
        lt = np.linalg.norm(d, axis=-1) / C_AU_DAY
        d = r - v * lt[..., None] - obs[:, None, :]
    dn = np.linalg.norm(d, axis=-1)
    ra = np.degrees(np.arctan2(d[..., 1], d[..., 0])) % 360
    dec = np.degrees(np.arcsin(d[..., 2] / dn))
    return ra, dec, dn


def predict(states, jd_tdb, obs):
    pv = integrate_to(states, jd_tdb)
    return radec_from(pv, obs) + (pv,)


def elements(state, mu=MU_BARY, helio_offset=None):
    r = np.array(state[:3], float)
    v = np.array(state[3:], float)
    if helio_offset is not None:
        r = r - helio_offset[:3]
        v = v - helio_offset[3:]
    r = R_EQ2ECL @ r
    v = R_EQ2ECL @ v
    rn = np.linalg.norm(r)
    a = 1 / (2 / rn - v @ v / mu)
    h = np.cross(r, v)
    ev = np.cross(v, h) / mu - r / rn
    e = np.linalg.norm(ev)
    inc = math.degrees(math.acos(h[2] / np.linalg.norm(h)))
    nvec = np.cross([0, 0, 1.0], h)
    node = math.degrees(math.atan2(nvec[1], nvec[0])) % 360
    peri = math.degrees(math.acos(np.clip(nvec @ ev / (np.linalg.norm(nvec) * e), -1, 1)))
    if ev[2] < 0:
        peri = 360 - peri
    return dict(a=a, e=e, q=a * (1 - e), Q=a * (1 + e), i=inc, node=node, peri=peri, r=rn)


def sun_state(jd_tdb=EPOCH):
    gm, p, v = planets_at(jd_tdb)[0]
    return np.r_[p, v]


def v_mag(H, r, delta, alpha_deg, G=0.15):
    a = math.radians(alpha_deg)
    phi1 = math.exp(-3.33 * math.tan(a / 2) ** 0.63)
    phi2 = math.exp(-1.87 * math.tan(a / 2) ** 1.22)
    return H + 5 * math.log10(r * delta) - 2.5 * math.log10((1 - G) * phi1 + G * phi2)
