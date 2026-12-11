"""Predict GCT0098 at past epochs from a fit JSON: nominal geocentric RA/Dec, 99% clone extent, r, Delta, V.

    python predict.py fit.json --start 1990-01-01 --end 2020-02-01 --step 10 --out pred.csv

V = H + 5 log10(r Delta) + 0.14 mag/deg x phase, with H_V = 7.5 (the finding's catalog value).
"""
import argparse
import csv

import numpy as np
from astropy.time import Time
import json

import nbody as NB

H_V, BETA = 7.5, 0.14


def clone_track(fit, times_utc, n=500, seed=2, stn="500"):
    st = np.array(fit["state"])
    cov = np.array(fit["cov"])
    rng = np.random.default_rng(seed)
    clones = np.vstack([st, rng.multivariate_normal(st, cov, size=n)])
    t = Time(times_utc)
    tdb = t.tdb.jd
    oxyz = NB.observer_bary(t, np.full(len(t), stn))
    tau = np.full(len(tdb), 35.0 / NB.C_AU_D)
    for _ in range(2):
        pos, _, _ = NB.propagate(st, fit["epoch_jd_tdb"], tdb - tau)
        tau = np.linalg.norm(pos[:, 0] - oxyz, axis=1) / NB.C_AU_D
    pos, _, _ = NB.propagate(clones, fit["epoch_jd_tdb"], tdb - tau)
    d = pos - oxyz[:, None, :]
    ra, dec = NB.radec(d)
    # Sun position for r and phase
    from astropy.coordinates import get_body_barycentric
    sun = get_body_barycentric("sun", t).xyz.to_value("au").T
    r = np.linalg.norm(pos[:, 0] - sun, axis=1)
    delta = np.linalg.norm(d[:, 0], axis=1)
    es = np.linalg.norm(oxyz - sun, axis=1)
    phase = np.degrees(np.arccos(np.clip((r ** 2 + delta ** 2 - es ** 2) / (2 * r * delta), -1, 1)))
    # elongation
    elong = np.degrees(np.arccos(np.clip((es ** 2 + delta ** 2 - r ** 2) / (2 * es * delta), -1, 1)))
    V = H_V + 5 * np.log10(r * delta) + BETA * phase
    return ra, dec, r, delta, phase, elong, V


def extent99(ra, dec):
    """Offsets of clones from the nominal (column 0) in arcsec; returns 99% radius, and semi-axes of the cloud."""
    dx = ((ra - ra[:, :1] + 180) % 360 - 180) * np.cos(np.radians(dec[:, :1])) * 3600
    dy = (dec - dec[:, :1]) * 3600
    rad = np.hypot(dx, dy)
    r99 = np.percentile(rad[:, 1:], 99, axis=1)
    sx = np.std(dx[:, 1:], axis=1)
    sy = np.std(dy[:, 1:], axis=1)
    return r99, sx, sy


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fit")
    ap.add_argument("--start", default="1990-01-01")
    ap.add_argument("--end", default="2020-02-01")
    ap.add_argument("--step", type=float, default=10.0)
    ap.add_argument("--n", type=int, default=500)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    fit = json.load(open(a.fit))
    t0, t1 = Time(a.start).jd, Time(a.end).jd
    times = Time(np.arange(t0, t1, a.step), format="jd", scale="utc")
    ra, dec, r, delta, phase, elong, V = clone_track(fit, times, n=a.n)
    r99, sx, sy = extent99(ra, dec)
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["date_utc", "jd_utc", "ra_deg", "dec_deg", "r_au", "delta_au", "phase_deg", "elong_deg", "V",
                    "sig_ra_arcsec", "sig_dec_arcsec", "r99_arcsec"])
        for k in range(len(times)):
            w.writerow([times[k].isot[:10], f"{times[k].jd:.5f}", f"{ra[k,0]:.6f}", f"{dec[k,0]:.6f}", f"{r[k]:.4f}",
                        f"{delta[k]:.4f}", f"{phase[k]:.3f}", f"{elong[k]:.1f}", f"{V[k]:.2f}", f"{sx[k]:.2f}",
                        f"{sy[k]:.2f}", f"{r99[k]:.2f}"])


if __name__ == "__main__":
    main()
