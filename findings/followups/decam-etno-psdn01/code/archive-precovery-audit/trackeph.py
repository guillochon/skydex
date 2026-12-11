"""Ephemeris of PSDN01 and its clones from a predict_track.py NPZ (Hermite interpolation of barycentric states).

Track(npz).radec(utc_times, stn) -> ra, dec arrays (n_times, n_particles), plus r_helio, delta, phase angle.
Track.ellipse(...) -> nominal RA/Dec, 1-sigma ellipse (a, b arcsec, PA east of north), V.
Track.ellipse(..., stn="500") with stn "500" is geocentric (used for the archive searches).
"""
import math, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import orbitlib as O

H_V = 7.32  # skydex page (DECam, G = 0.15)


class Track:
    def __init__(self, npz):
        d = np.load(npz)
        self.t = d["t_tdb"]
        self.pv = d["pv"]
        self.step = float(self.t[1] - self.t[0])

    def bary(self, jd_tdb):
        """(n_times, n_particles, 6) barycentric states at TDB times."""
        jd = np.atleast_1d(jd_tdb)
        k = np.clip(((jd - self.t[0]) // self.step).astype(int), 0, len(self.t) - 2)
        s = ((jd - self.t[k]) / self.step)[:, None, None]
        h = self.step
        p0, p1 = self.pv[k, :, :3], self.pv[k + 1, :, :3]
        v0, v1 = self.pv[k, :, 3:] * h, self.pv[k + 1, :, 3:] * h
        s2, s3 = s * s, s * s * s
        pos = (2 * s3 - 3 * s2 + 1) * p0 + (s3 - 2 * s2 + s) * v0 + (-2 * s3 + 3 * s2) * p1 + (s3 - s2) * v1
        vel = ((6 * s2 - 6 * s) * p0 + (3 * s2 - 4 * s + 1) * v0 + (-6 * s2 + 6 * s) * p1 + (3 * s2 - 2 * s) * v1) / h
        return np.concatenate([pos, vel], -1)

    def radec(self, utc, stn="500"):
        utc = list(np.atleast_1d(utc))
        stns = [stn] * len(utc) if isinstance(stn, str) else list(stn)
        jd, obs = O.observer_bary(utc, stns)
        pv = self.bary(jd)
        ra, dec, delta = O.radec_from(pv, obs)
        return jd, obs, pv, ra, dec, delta

    def ellipse(self, utc, stn="500"):
        jd, obs, pv, ra, dec, delta = self.radec(utc, stn)
        out = []
        from astropy.coordinates import get_body_barycentric
        from astropy.time import Time
        sunp = get_body_barycentric("sun", Time(jd, format="jd", scale="tdb")).xyz.to_value("au").T
        for k in range(len(jd)):
            dx = ((ra[k] - ra[k, 0] + 180) % 360 - 180) * math.cos(math.radians(dec[k, 0])) * 3600
            dy = (dec[k] - dec[k, 0]) * 3600
            C = np.cov(np.vstack([dx[1:], dy[1:]]))
            w, v = np.linalg.eigh(C)
            a, b = math.sqrt(w[1]), math.sqrt(max(w[0], 0))
            pa = math.degrees(math.atan2(v[0, 1], v[1, 1])) % 180
            rh = np.linalg.norm(pv[k, 0, :3] - sunp[k])
            de = delta[k, 0]
            ro = np.linalg.norm(obs[k] - sunp[k])
            alpha = math.degrees(math.acos(np.clip((rh ** 2 + de ** 2 - ro ** 2) / (2 * rh * de), -1, 1)))
            out.append(dict(jd_tdb=float(jd[k]), ra=float(ra[k, 0]), dec=float(dec[k, 0]), a=a, b=b, pa=pa,
                            max_off=float(np.max(np.hypot(dx, dy))), r=float(rh), delta=float(de), alpha=alpha,
                            V=O.v_mag(H_V, rh, de, alpha)))
        return out
