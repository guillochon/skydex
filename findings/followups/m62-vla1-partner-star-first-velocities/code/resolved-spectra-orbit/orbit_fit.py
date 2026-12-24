"""Circular-orbit search on the M62-VLA1 partner-star velocities (STIS + MUSE).

One period, amplitude and phase; a separate zero point for each instrument.
Needs numpy only. Run from any folder:  python3 orbit_fit.py [tight|wide|paper] [shuffles]
"""
import csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load(which):
    s = np.array([[float(r[k]) for k in ("mjd_tdb_bary_mid", "v", "e")]
                  for r in csv.DictReader(open(os.path.join(HERE, "stis_velocities.csv")))])
    m = np.array([[float(r["mjd_tdb_bary_mid"]), float(r["v_" + which]), float(r["e_" + which])]
                  for r in csv.DictReader(open(os.path.join(HERE, "muse_velocities.csv"))) if r["v_" + which]])
    m = m[m[:, 2] < 27]                       # drop failed or very weak spectra
    k = np.round(m[:, 0] * 2).astype(int)     # combine exposures of one night
    out = []
    for q in np.unique(k):
        r = m[k == q]
        w = 1 / (r[:, 2] ** 2 + 12 ** 2)      # 12 km/s per exposure, 22 km/s per night (crowding)
        out.append([np.sum(w * r[:, 0]) / w.sum(), np.sum(w * r[:, 1]) / w.sum(), np.sqrt(1 / w.sum() + 22 ** 2)])
    return s, np.array(out)


def scan(sets, f, chunk=3000):
    """chi-squared, amplitude, phase for a sine common to all sets."""
    res = []
    for i in range(0, len(f), chunk):
        g = f[i:i + chunk]
        cc = sn = cs = a = b = 0
        yy = 0
        for t, v, e in sets:
            w = 1 / e ** 2
            c = lambda x: x - (x * w).sum(-1, keepdims=True) / w.sum()
            ph = 2 * np.pi * np.outer(g, t - 58000)
            C, S, y = c(np.cos(ph)), c(np.sin(ph)), c(v)
            cc = cc + (C * C * w).sum(1); sn = sn + (S * S * w).sum(1); cs = cs + (C * S * w).sum(1)
            a = a + (C * y * w).sum(1); b = b + (S * y * w).sum(1); yy += (y * y * w).sum()
        D = cc * sn - cs ** 2
        A, B = (a * sn - b * cs) / D, (b * cc - a * cs) / D
        res.append(np.c_[yy - A * a - B * b, np.hypot(A, B), np.arctan2(B, A)])
    return np.concatenate(res)


def constant(d):
    w = 1 / d[:, 2] ** 2
    return np.sum(w * (d[:, 1] - np.average(d[:, 1], weights=w)) ** 2)


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "tight"
    nsh = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    s, m = load(which)
    f = np.arange(1 / 20.0, 1 / 0.8, 1 / (1585 * 8.0))
    print(which, "STIS visits", len(s), "MUSE nights", len(m), "constant-star chi2 %.1f + %.1f" % (constant(s), constant(m)))
    x = scan([s.T, m.T], f)
    seen = []
    for j in np.argsort(x[:, 0])[:9000]:
        if all(abs(f[j] - g) > 0.0015 for g in seen):
            seen.append(f[j])
            print("  P = %.5f d  chi2 = %.1f  K = %.0f km/s" % (1 / f[j], x[j, 0], x[j, 1]))
        if len(seen) == 5:
            break
    r = np.random.default_rng(1)
    f2 = np.arange(1 / 20.0, 1 / 0.8, 1 / (1585 * 6.0))
    best = scan([s.T, m.T], f2)[:, 0].min()
    n = [0, 0]
    for _ in range(nsh):
        i, k = r.permutation(len(s)), r.permutation(len(m))
        n[0] += scan([(s[:, 0], s[i, 1], s[i, 2]), m.T], f2)[:, 0].min() <= best
        n[1] += scan([s.T, (m[:, 0], m[k, 1], m[k, 2])], f2)[:, 0].min() <= best
    print("shuffles as good as the data: STIS visits %d, MUSE nights %d, of %d" % (*n, nsh))
