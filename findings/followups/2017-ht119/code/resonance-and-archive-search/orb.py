"""Shared N-body orbit machinery for 2017 HT119: ephemeris, observer positions, propagation, residuals.

Frame: ICRF equatorial, Solar System barycentre, units au and day, time TDB.
Massive bodies: Sun, Mercury, Venus, Earth-Moon barycentre, Mars, Jupiter, Saturn, Uranus, Neptune, Pluto
(DE440s states and DE440 GM values). The TNO is a massless test particle; REBOUND IAS15.
Astrometric positions: light time iterated, no aberration (the reference stars carry the same aberration).
"""
import json
import numpy as np
import rebound
from astropy.time import Time
from astropy.utils.data import download_file
from jplephem.spk import SPK
from astropy.coordinates import EarthLocation
import astropy.units as u

C = 173.1446326846693          # au/day
AU_KM = 149597870.7
DE440S = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp"
# DE440 GM, au^3/day^2
GM = {"sun": 0.2959122082841196e-03, "mercury": 0.4912500194889318e-10, "venus": 0.7243452332644119e-09,
      "emb": 0.8997011390199871e-09, "mars": 0.9549548695550771e-10, "jupiter": 0.2825345840833870e-06,
      "saturn": 0.8459715185680659e-07, "uranus": 0.1292024916781969e-07, "neptune": 0.1524358900784276e-07,
      "pluto": 0.2175096464893358e-11}
SEG = {"sun": 10, "mercury": 1, "venus": 2, "emb": 3, "mars": 4, "jupiter": 5, "saturn": 6, "uranus": 7,
       "neptune": 8, "pluto": 9}
# MPC parallax constants: lon (deg E), rho cos phi', rho sin phi'
STATIONS = {"T14": (204.53109, 0.941717, +0.337240), "W84": (289.19358, 0.865572, -0.499793),
            "X05": (289.25058, 0.864981, -0.500958), "568": (204.5278, 0.94171, +0.33725),
            "807": (289.1941, 0.86560, -0.49980), "809": (289.26626, 0.873440, -0.486052),
            "I11": (289.26345, 0.865020, -0.500901), "309": (289.59569, 0.909943, -0.414336),
            "500": (0.0, 0.0, 0.0)}

_kernel = None


def kernel():
    global _kernel
    if _kernel is None:
        _kernel = SPK.open(download_file(DE440S, cache=True))
    return _kernel


def body_bary(name, jd_tdb):
    """Barycentric position (au) and velocity (au/d) of a body at TDB Julian date(s)."""
    k = kernel()
    p, v = k[0, SEG[name]].compute_and_differentiate(jd_tdb)
    return np.asarray(p) / AU_KM, np.asarray(v) / AU_KM


def earth_bary(jd_tdb):
    k = kernel()
    p1, v1 = k[0, 3].compute_and_differentiate(jd_tdb)
    p2, v2 = k[3, 399].compute_and_differentiate(jd_tdb)
    return (np.asarray(p1) + np.asarray(p2)) / AU_KM, (np.asarray(v1) + np.asarray(v2)) / AU_KM


def observer_bary(t_utc_iso, stn):
    """Barycentric ICRF position (au, shape (n,3)) of observatory stn at UTC times (iso strings or Time)."""
    t = Time(t_utc_iso, scale="utc") if not isinstance(t_utc_iso, Time) else t_utc_iso
    t = Time(np.atleast_1d(t.jd), format="jd", scale="utc")
    eb, _ = earth_bary(t.tdb.jd)
    eb = eb.T
    lon, rc, rs = STATIONS[stn]
    if rc == 0 and rs == 0:
        return eb
    R = 6378.137
    loc = EarthLocation.from_geocentric(R * rc * np.cos(np.radians(lon)), R * rc * np.sin(np.radians(lon)),
                                        R * rs, unit=u.km)
    pos, _ = loc.get_gcrs_posvel(t)
    topo = np.vstack([pos.x.to_value(u.km), pos.y.to_value(u.km), pos.z.to_value(u.km)]).T / AU_KM
    return eb + topo


def make_sim(t0, tests, integrator="ias15", planets=None):
    """REBOUND simulation at TDB jd t0 with the massive bodies and test particles (rows: x,y,z,vx,vy,vz)."""
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.G = 1.0
    sim.integrator = integrator
    names = planets or ["sun", "mercury", "venus", "emb", "mars", "jupiter", "saturn", "uranus", "neptune", "pluto"]
    for nm in names:
        p, v = body_bary(nm, t0)
        m = GM[nm]
        if nm == "sun" and planets is not None:          # fold the omitted bodies into the Sun
            m = GM["sun"] + sum(GM[b] for b in GM if b not in names)
        sim.add(m=m, x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.N_active = sim.N
    sim.testparticle_type = 0
    for s in np.atleast_2d(tests):
        sim.add(x=s[0], y=s[1], z=s[2], vx=s[3], vy=s[4], vz=s[5])
    sim.t = t0
    return sim, len(names)


def propagate(state0s, t0, times):
    """States (n_times, n_particles, 6) of test particles at TDB jd times, from states at t0."""
    times = np.asarray(times, float)
    out = np.zeros((len(times), len(np.atleast_2d(state0s)), 6))
    for side in (times < t0, times >= t0):
        idx = np.where(side)[0]
        if not len(idx):
            continue
        order = idx[np.argsort(np.abs(times[idx] - t0))]
        sim, nm = make_sim(t0, state0s)
        for k in order:
            sim.integrate(times[k], exact_finish_time=1)
            for j in range(sim.N - nm):
                p = sim.particles[nm + j]
                out[k, j] = (p.x, p.y, p.z, p.vx, p.vy, p.vz)
    return out


def astrometric(states_at_t, obs_pos):
    """RA, Dec (deg) and distance (au) with light time (linear back-step in the state).
    states_at_t: (n_times, n_part, 6); obs_pos (n_times, 3)."""
    x = states_at_t[..., :3]
    v = states_at_t[..., 3:]
    rho = x - obs_pos[:, None, :]
    for _ in range(3):
        tau = np.linalg.norm(rho, axis=-1, keepdims=True) / C
        rho = x - v * tau - obs_pos[:, None, :]
    d = np.linalg.norm(rho, axis=-1)
    ra = np.degrees(np.arctan2(rho[..., 1], rho[..., 0])) % 360
    dec = np.degrees(np.arcsin(rho[..., 2] / d))
    return ra, dec, d


def load_ades(path):
    rows = json.load(open(path))[0]["ADES_DF"]
    out = []
    for r in rows:
        out.append(dict(t=r["obstime"].rstrip("Z"), ra=float(r["ra"]), dec=float(r["dec"]),
                        sra=float(r["rmsra"]), sdec=float(r["rmsdec"]), stn=r["stn"], band=r["band"],
                        mag=float(r["mag"]) if r["mag"] else np.nan, remarks=r.get("remarks") or ""))
    return out


def v_mag(H, r, delta, alpha_deg, G=0.15):
    a = np.radians(alpha_deg)
    p1 = np.exp(-3.33 * np.tan(a / 2) ** 0.63)
    p2 = np.exp(-1.87 * np.tan(a / 2) ** 1.22)
    return H + 5 * np.log10(r * delta) - 2.5 * np.log10((1 - G) * p1 + G * p2)


def elements(state, t_tdb, primary="bary"):
    """Osculating a, e, i (ecliptic J2000), node, peri, M, q of a test-particle state; primary 'bary' or 'helio'."""
    eps = np.radians(84381.448 / 3600)
    R = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
    sim, nm = make_sim(t_tdb, state)
    ps = sim.particles
    if primary == "bary":
        com = sim.com(last=nm)
        M = sum(ps[k].m for k in range(nm))
        px, pv = np.array(com.xyz), np.array(com.vxyz)
    else:
        M = ps[0].m
        px, pv = np.array(ps[0].xyz), np.array(ps[0].vxyz)
    x = R @ (np.array(state[:3]) - px)
    v = R @ (np.array(state[3:]) - pv)
    s2 = rebound.Simulation()
    s2.G = 1.0
    s2.add(m=M)
    s2.add(x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
    o = s2.particles[1].orbit(primary=s2.particles[0])
    return dict(a=o.a, e=o.e, i=np.degrees(o.inc), node=np.degrees(o.Omega) % 360,
                peri=np.degrees(o.omega) % 360, M=np.degrees(o.M) % 360, q=o.a * (1 - o.e), Q=o.a * (1 + o.e))
