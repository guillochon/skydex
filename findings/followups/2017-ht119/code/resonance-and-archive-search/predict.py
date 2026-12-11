"""Predicted astrometric position, clone spread and V of 2017 HT119 at given UTC times, from a fit npz.

    python predict.py <fit.npz> <out.csv> <station> (--yearly Y1 Y2 | <times.txt>)
times.txt: one ISO UTC time per line (an optional second column is copied as a label).
"""
import os, sys
import numpy as np
from astropy.time import Time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import orb

H_V = 4.01
N_CLONE = 300


def main():
    fit, out, stn = sys.argv[1:4]
    if sys.argv[4] == "--yearly":
        y1, y2 = int(sys.argv[5]), int(sys.argv[6])
        times = [f"{y}-06-01T05:00:00" for y in range(y1, y2 + 1)]
        labels = [""] * len(times)
    else:
        lines = [l.split(None, 1) for l in open(sys.argv[4]) if l.strip()]
        times = [l[0] for l in lines]
        labels = [l[1].strip() if len(l) > 1 else "" for l in lines]
    d = np.load(fit)
    rng = np.random.default_rng(7)
    states = np.vstack([d["state"], rng.multivariate_normal(d["state"], d["cov"], N_CLONE)])
    t = Time(times, scale="utc")
    X = orb.propagate(states, float(d["t0"]), t.tdb.jd)
    P = orb.observer_bary(t, stn)
    ra, dec, dist = orb.astrometric(X, P)
    sun, _ = orb.body_bary("sun", t.tdb.jd)
    with open(out, "w") as f:
        f.write("utc,label,ra_deg,dec_deg,sig_major_arcsec,sig_minor_arcsec,pa_deg,r_au,delta_au,phase_deg,V\n")
        for k in range(len(t)):
            dx = ((ra[k, 1:] - ra[k, 0] + 180) % 360 - 180) * np.cos(np.radians(dec[k, 0])) * 3600
            dy = (dec[k, 1:] - dec[k, 0]) * 3600
            C = np.cov(np.vstack([dx, dy]))
            w, v = np.linalg.eigh(C)
            pa = np.degrees(np.arctan2(v[0, 1], v[1, 1])) % 180
            xs = X[k, 0, :3] - sun[:, k]
            r = np.linalg.norm(xs)
            rho = X[k, 0, :3] - P[k]
            alpha = np.degrees(np.arccos(np.dot(xs, rho) / r / np.linalg.norm(rho)))
            V = orb.v_mag(H_V, r, dist[k, 0], alpha)
            f.write(f"{times[k]},{labels[k]},{ra[k,0]:.6f},{dec[k,0]:.6f},{np.sqrt(w[1]):.3f},{np.sqrt(w[0]):.3f},"
                    f"{pa:.1f},{r:.3f},{dist[k,0]:.3f},{alpha:.3f},{V:.2f}\n")


if __name__ == "__main__":
    main()
