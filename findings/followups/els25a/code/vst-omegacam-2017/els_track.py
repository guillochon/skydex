#!/usr/bin/env python3
"""N-body clone track for ELS25A.

The fit of orbit.py (Sun + 8 planets, REBOUND IAS15) is integrated with clones drawn from its covariance and stored
on a 2-day grid; NTrack interpolates it and returns topocentric astrometric directions (light time iterated) for the
nominal orbit and the clones, distances and the predicted V. Two-body propagation is not used: over 2005-2027 it
differs from the N-body path by up to 7" (twobody_check). Times: MJD UTC.

    python els_track.py build FIT.json OUT.npz [n_clones] [jd_lo] [jd_hi]
    python els_track.py twobody FIT.json        (two-body vs N-body check)
    python els_track.py table OUT.npz            (yearly position, 1-sigma ellipse, V)
"""
import json, math, sys
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import orbit as O

STEP = 2.0
H_V, G_SLOPE = 9.72, 0.15     # finding page: H_r(G=0.15) = 9.48, H_V = 9.72


def build(fit_json, out, n=300, jd_lo=2449000.5, jd_hi=2461420.5, seed=11):
    F = json.loads(Path(fit_json).read_text())
    st, cov = np.array(F["state"]), np.array(F["cov"])
    rng = np.random.default_rng(seed)
    S = np.vstack([st, rng.multivariate_normal(st, cov, n)])
    t0 = F["t0_tdb_jd"]
    tb = np.arange(t0, jd_lo - STEP, -STEP)[::-1]
    tf = np.arange(t0 + STEP, jd_hi + STEP, STEP)
    times = np.r_[tb, tf]
    pv = O.propagate(S, times, t0)
    np.savez_compressed(out, t_tdb=times, X=pv[..., :3].astype(np.float64), V=pv[..., 3:].astype(np.float64))
    print(f"{len(times)} epochs x {len(S)} particles -> {out}")


def v_mag(r, delta, alpha_deg):
    a = np.radians(alpha_deg)
    phi1 = np.exp(-3.33 * np.tan(a / 2) ** 0.63)
    phi2 = np.exp(-1.87 * np.tan(a / 2) ** 1.22)
    return H_V + 5 * np.log10(r * delta) - 2.5 * np.log10((1 - G_SLOPE) * phi1 + G_SLOPE * phi2)


class NTrack:
    """Track: dirs(t) for the nominal orbit, clones(t) for the samples."""

    def __init__(self, npz, stn="W84"):
        d = np.load(npz)
        self.t, self.X, self.Vv = d["t_tdb"], d["X"], d["V"]
        self.stn = stn
        self.p = np.zeros(6)
        self.cov = np.eye(6)
        self.sigma = 0.15
        self.rms = 0.15

    def _interp(self, tdb):
        """Cubic (Lagrange) interpolation of positions for all particles: (m, k, 3)."""
        tdb = np.atleast_1d(tdb)
        k = np.clip(np.searchsorted(self.t, tdb) - 2, 0, len(self.t) - 4)
        out = np.zeros((len(tdb), self.X.shape[1], 3))
        vel = np.zeros_like(out)
        for j in range(4):
            w = np.ones(len(tdb))
            for m in range(4):
                if m != j:
                    w *= (tdb - self.t[k + m]) / (self.t[k + j] - self.t[k + m])
            out += w[:, None, None] * self.X[k + j]
            vel += w[:, None, None] * self.Vv[k + j]
        return out, vel

    def geometry(self, mjd_utc):
        t = Time(np.atleast_1d(mjd_utc), format="mjd", scale="utc")
        obs = O.observer_bary(t, self.stn)
        x, v = self._interp(t.tdb.jd)
        tau = np.linalg.norm(x - obs[:, None], axis=-1) / O.C_AU_DAY
        for _ in range(3):
            xr = x - v * tau[..., None]
            tau = np.linalg.norm(xr - obs[:, None], axis=-1) / O.C_AU_DAY
        xr = x - v * tau[..., None]
        g = xr - obs[:, None]
        Rg = np.linalg.norm(g, axis=-1)
        from astropy.coordinates import get_body_barycentric
        import astropy.units as u
        s = get_body_barycentric("sun", t, ephemeris="builtin").xyz.to_value(u.au).T
        R = np.linalg.norm(xr - s[:, None], axis=-1)
        return g / Rg[..., None], R, Rg, xr, obs, s

    def dirs(self, t, p=None):
        u, R, Rg, *_ = self.geometry(t)
        if p is None:
            return u[:, 0], R[:, 0], Rg[:, 0]
        return np.swapaxes(u, 0, 1), R.T, Rg.T

    def clones(self, t, n):
        u, *_ = self.geometry(t)
        return np.swapaxes(u[:, : n + 1], 0, 1)            # (k, m, 3), row 0 = nominal

    def vmag(self, t):
        u, R, Rg, xr, obs, s = self.geometry(t)
        rs = xr[:, 0] - s
        ro = xr[:, 0] - obs
        alpha = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", rs, ro) / (R[:, 0] * Rg[:, 0]), -1, 1)))
        return v_mag(R[:, 0], Rg[:, 0], alpha)


def twobody_check(fit_json):
    """Sky offset between N-body and barycentric two-body propagation of the nominal state, 2005-2027."""
    F = json.loads(Path(fit_json).read_text())
    st, t0 = np.array(F["state"]), F["t0_tdb_jd"]
    jd = np.array([Time(f"{y}-01-01").tdb.jd for y in range(2005, 2028, 2)])
    pv = O.propagate(st, jd, t0)[:, 0, :3]
    mu = O.GM_SUN * (1 + sum(O.MRAT.values()))
    sim = __import__("rebound").Simulation()
    sim.G = 1.0
    sim.add(m=mu)
    sim.add(x=st[0], y=st[1], z=st[2], vx=st[3], vy=st[4], vz=st[5])
    sim.t = t0
    out = []
    for k, j in enumerate(jd):
        sim.integrate(j)
        p = sim.particles[1]
        xb = np.array([p.x, p.y, p.z])
        t = Time(j, format="jd", scale="tdb")
        e = O.observer_bary(t.reshape(1), "500")[0]
        a1, d1 = pv[k] - e, xb - e
        ang = math.degrees(math.acos(np.clip(a1 @ d1 / np.linalg.norm(a1) / np.linalg.norm(d1), -1, 1))) * 3600
        out.append((t.utc.iso[:10], round(ang, 1)))
    print("two-body (barycentric, GM Sun+planets) minus N-body, arcsec:", out)
    return out


def table(npz):
    tr = NTrack(npz)
    print("date        RA        Dec     r_au  delta   V   1sig_a\"  1sig_b\"  3sig_max\"")
    rows = []
    for y in range(1995, 2027):
        for md in ("-01-01", "-09-01", "-12-01"):
            mjd = Time(f"{y}{md}").mjd
            us = tr.clones(mjd, 300)[:, 0]
            ra, dec = np.degrees(np.arctan2(us[:, 1], us[:, 0])) % 360, np.degrees(np.arcsin(us[:, 2]))
            e = ((ra - ra[0] + 180) % 360 - 180) * math.cos(math.radians(dec[0])) * 3600
            n = (dec - dec[0]) * 3600
            c = np.cov(np.stack([e[1:], n[1:]]))
            w = np.sqrt(np.linalg.eigvalsh(c))
            _, R, Rg = tr.dirs(mjd)
            V = float(tr.vmag(mjd)[0])
            rows.append(dict(date=f"{y}{md}", ra=float(ra[0]), dec=float(dec[0]), r=float(R[0]), delta=float(Rg[0]), V=V,
                             sig_a=float(w[1]), sig_b=float(w[0]), max3=float(np.max(np.hypot(e, n)))))
            print(f"{y}{md} {ra[0]:9.4f} {dec[0]:8.4f} {R[0]:6.2f} {Rg[0]:6.2f} {V:5.2f} {w[1]:8.2f} {w[0]:8.2f} {rows[-1]['max3']:8.1f}")
    Path(npz).with_suffix(".table.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "build":
        build(sys.argv[2], sys.argv[3], *(int(x) if i == 0 else float(x) for i, x in enumerate(sys.argv[4:])))
    elif c == "twobody":
        twobody_check(sys.argv[2])
    elif c == "table":
        table(sys.argv[2])
