"""N-body model for HV17020 (from the GCT0098 follow-up): Sun + 8 planets from JPL DE440s, REBOUND IAS15, light time, topocentric observer (W84 DECam, T09 Subaru).

Used by fit_orbit.py (least squares + covariance) and predict.py (clones to past epochs).
"""
import math
import re
from pathlib import Path

import numpy as np
import rebound
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time

solar_system_ephemeris.set("de440s")
C_AU_D = 173.144632674240
GM_SUN = 0.01720209895 ** 2  # au^3/d^2
# GM ratios (DE440) for planets incl. moons
MASS_RATIO = {"mercury": 6023657.33, "venus": 408523.7187, "earth": 332946.0487 * 1.0 / (1 + 1 / 81.3005682),
              "mars": 3098703.59, "jupiter": 1047.348644, "saturn": 3497.901768, "uranus": 22902.95170,
              "neptune": 19412.25977}
# earth entry above: Earth+Moon system ratio 328900.56 is the standard value; use it
MASS_RATIO["earth"] = 328900.5596
PLANETS = ["mercury", "venus", "earth", "mars", "jupiter", "saturn", "uranus", "neptune"]

SITES = {
    "W84": EarthLocation.from_geodetic(-70.80653 * u.deg, -30.16952 * u.deg, 2207 * u.m),  # Blanco/DECam
    "T09": EarthLocation.from_geodetic(-155.4767 * u.deg, 19.8256 * u.deg, 4139 * u.m),  # Subaru
    "T14": EarthLocation.from_geodetic(-155.4681 * u.deg, 19.8253 * u.deg, 4204 * u.m),  # CFHT
    "568": EarthLocation.from_geodetic(-155.4681 * u.deg, 19.8259 * u.deg, 4204 * u.m),  # Mauna Kea
    "F51": EarthLocation.from_geodetic(-156.2569 * u.deg, 20.7075 * u.deg, 3055 * u.m),  # PS1
    "309": EarthLocation.from_geodetic(-70.4045 * u.deg, -24.6272 * u.deg, 2635 * u.m),  # Paranal (VST)
    "645": EarthLocation.from_geodetic(-105.8203 * u.deg, 32.7803 * u.deg, 2788 * u.m),  # SDSS APO
}


def read_psv(path, trk=None):
    """Rows of an ADES PSV (several header blocks allowed). Returns dict of arrays."""
    rows, hdr = [], None
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line[0] in "#!":
            continue
        f = [x.strip() for x in line.split("|")]
        if f[0] in ("trkSub", "permID", "provID"):
            hdr = f
            continue
        d = dict(zip(hdr, f))
        if trk and d.get("trkSub", d.get("provID")) != trk:
            continue
        rows.append(d)
    t = Time([r["obsTime"].rstrip("Z") for r in rows], format="isot", scale="utc")
    return dict(t=t, ra=np.array([float(r["ra"]) for r in rows]), dec=np.array([float(r["dec"]) for r in rows]),
                sra=np.array([float(r["rmsRA"]) for r in rows]), sdec=np.array([float(r["rmsDec"]) for r in rows]),
                stn=np.array([r["stn"] for r in rows]), rows=rows)


def observer_bary(t, stn):
    """Barycentric ICRS position (au) of the observer(s) at UTC Time t (array), stn array of codes or '500'."""
    t = Time(t)
    stn = np.broadcast_to(np.asarray(stn), t.shape)
    pe, _ = get_body_barycentric_posvel("earth", t)
    out = pe.xyz.to_value(u.au).T.copy()
    for code in set(stn.tolist()):
        if code == "500":
            continue
        m = stn == code
        g, _ = SITES[code].get_gcrs_posvel(t[m])
        out[m] += g.xyz.to_value(u.au).T
    return out


def make_sim(t0_tdb_jd):
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.G = GM_SUN
    t = Time(t0_tdb_jd, format="jd", scale="tdb")
    p, v = get_body_barycentric_posvel("sun", t)
    sim.add(m=1.0, x=p.x.to_value(u.au), y=p.y.to_value(u.au), z=p.z.to_value(u.au),
            vx=v.x.to_value(u.au / u.d), vy=v.y.to_value(u.au / u.d), vz=v.z.to_value(u.au / u.d))
    for name in PLANETS:
        body = "earth-moon-barycenter" if name == "earth" else name
        p, v = get_body_barycentric_posvel(body, t)
        sim.add(m=1.0 / MASS_RATIO[name], x=p.x.to_value(u.au), y=p.y.to_value(u.au), z=p.z.to_value(u.au),
                vx=v.x.to_value(u.au / u.d), vy=v.y.to_value(u.au / u.d), vz=v.z.to_value(u.au / u.d))
    sim.N_active = sim.N
    sim.integrator = "ias15"
    sim.t = 0.0
    return sim


def unit_vec(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def radec(vec):
    r = np.linalg.norm(vec, axis=-1)
    ra = np.degrees(np.arctan2(vec[..., 1], vec[..., 0])) % 360
    dec = np.degrees(np.arcsin(vec[..., 2] / r))
    return ra, dec


def _build(states, t0, variations):
    sim = make_sim(t0)
    for s in states:
        sim.add(x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
    vars_ = []
    if variations:
        ip = sim.N - 1
        for k in range(6):
            var = sim.add_variation()
            setattr(var.particles[ip], ["x", "y", "z", "vx", "vy", "vz"][k], 1.0)
            vars_.append(var)
    return sim, vars_


def propagate(states, t0_tdb_jd, times_tdb_jd, variations=False):
    """Integrate test particles (N,6 barycentric ICRS) from t0 to each time.
    Returns pos (T,N,3), vel (T,N,3) and, with variations (N must be 1), the 6x6 state transition per time (T,6,6)."""
    states = np.atleast_2d(states)
    times = np.atleast_1d(np.asarray(times_tdb_jd, float))
    pos = np.zeros((len(times), len(states), 3))
    vel = np.zeros_like(pos)
    stm = np.zeros((len(times), 6, 6)) if variations else None
    for sign in (+1, -1):
        dt = times - t0_tdb_jd
        idx = np.where(dt >= 0)[0] if sign > 0 else np.where(dt < 0)[0]
        if not len(idx):
            continue
        idx = idx[np.argsort(np.abs(dt[idx]))]
        sim, vars_ = _build(states, t0_tdb_jd, variations)
        sim.dt = 5.0 * sign
        na = sim.N_active
        for i in idx:
            sim.integrate(dt[i], exact_finish_time=1)
            ps = sim.particles
            for j in range(len(states)):
                p = ps[na + j]
                pos[i, j] = (p.x, p.y, p.z)
                vel[i, j] = (p.vx, p.vy, p.vz)
            if variations:
                for k in range(6):
                    q = vars_[k].particles[na]
                    stm[i, :, k] = (q.x, q.y, q.z, q.vx, q.vy, q.vz)
    return pos, vel, stm


def model_radec(state, t0, t_utc, obs_xyz, variations=False):
    """Astrometric RA/Dec with light time (one iteration on top of a first guess) for one state."""
    tdb = Time(t_utc).tdb.jd
    tau = np.full(len(tdb), 35.0 / C_AU_D)
    for _ in range(2):
        pos, vel, stm = propagate(state, t0, tdb - tau, variations=variations)
        d = pos[:, 0] - obs_xyz
        tau = np.linalg.norm(d, axis=1) / C_AU_D
    pos, vel, stm = propagate(state, t0, tdb - tau, variations=variations)
    d = pos[:, 0] - obs_xyz
    return d, stm


def helio_elements(state, t0):
    """Heliocentric and barycentric osculating ecliptic elements (a, e, i, node, peri, M, q) at t0."""
    t = Time(t0, format="jd", scale="tdb")
    eps = math.radians(84381.406 / 3600)
    R = np.array([[1, 0, 0], [0, math.cos(eps), math.sin(eps)], [0, -math.sin(eps), math.cos(eps)]])
    out = {}
    ps, vs = get_body_barycentric_posvel("sun", t)
    sun = np.r_[ps.xyz.to_value(u.au), vs.xyz.to_value(u.au / u.d)]
    gm_tot = GM_SUN * (1 + sum(1 / m for m in MASS_RATIO.values()))
    for center, ref, mu in (("helio", sun, GM_SUN), ("bary", np.zeros(6), gm_tot)):
        r = R @ (state[:3] - ref[:3])
        v = R @ (state[3:] - ref[3:])
        sim = rebound.Simulation()
        sim.G = mu
        sim.add(m=1.0)
        sim.add(x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])
        o = sim.particles[1].orbit(primary=sim.particles[0])
        out[center] = dict(a=o.a, e=o.e, i=math.degrees(o.inc), node=math.degrees(o.Omega) % 360,
                           peri=math.degrees(o.omega) % 360, M=math.degrees(o.M) % 360, q=o.a * (1 - o.e),
                           Q=o.a * (1 + o.e), Tperi_jd=t0 - o.M / o.n if o.n else None)
    return out
