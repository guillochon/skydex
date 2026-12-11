"""Predict geocentric (or site) RA/Dec, clone spread and V at given epochs from a saved fit.

    python predict.py FIT.npz [yearly | JD_UTC ...] [--site CODE]
"""
import sys, math
import numpy as np
from astropy.time import Time
import orbitlib as O

H_V, G = 3.91, 0.15


def vmag(r, delta, alpha):
    a = math.radians(alpha)
    p1 = math.exp(-3.33 * math.tan(a / 2) ** 0.63); p2 = math.exp(-1.87 * math.tan(a / 2) ** 1.22)
    return H_V + 5 * math.log10(r * delta) - 2.5 * math.log10((1 - G) * p1 + G * p2)


def run(fitfile, jds, site="500", nclone=300, seed=1):
    f = np.load(fitfile)
    st, cov, t0 = f["state"], f["cov"], float(f["t0"])
    rng = np.random.default_rng(seed)
    clones = np.r_[st[None], rng.multivariate_normal(st, cov, nclone)]
    t = Time(jds, format="jd", scale="utc")
    obs = O.observer_bary(t, site)
    uv, dist, X = O.predict(clones, t0, t, obs)
    ra, dec = O.radec(uv)
    rows = []
    for i in range(len(jds)):
        sun, _ = O.bary_body("sun", t[i].tdb)
        r = np.linalg.norm(X[i, 0] - sun); d = dist[i, 0]
        alpha = math.degrees(math.acos(np.dot(X[i, 0] - sun, X[i, 0] - obs[i]) / (r * d)))
        e, n = O.tangent_offsets(ra[i], dec[i], ra[i, 0], dec[i, 0])
        C = np.cov(np.vstack([e[1:], n[1:]]))
        w, v = np.linalg.eigh(C)
        pa = math.degrees(math.atan2(v[0, 1], v[1, 1])) % 180  # major axis PA (E of N)
        rows.append(dict(jd=jds[i], iso=t[i].iso[:16], ra=ra[i, 0], dec=dec[i, 0], r=r, delta=d, alpha=alpha,
                         V=vmag(r, d, alpha), smaj=math.sqrt(w[1]), smin=math.sqrt(w[0]), pa=pa,
                         p99=float(np.percentile(np.hypot(e[1:], n[1:]), 99))))
    return rows


if __name__ == "__main__":
    args = sys.argv[1:]
    site = "500"
    if "--site" in args:
        k = args.index("--site"); site = args[k + 1]; del args[k:k + 2]
    fitfile = args[0]
    if args[1] == "yearly":
        jds = [Time(f"{y}-01-01").jd for y in range(1985, 2027)]
    else:
        jds = [float(x) for x in args[1:]]
    for r in run(fitfile, jds, site):
        print(f"{r['iso']} RA {r['ra']:9.5f} Dec {r['dec']:+9.5f} r {r['r']:6.2f} D {r['delta']:6.2f} V {r['V']:5.2f} "
              f"1sig {r['smaj']:8.2f}x{r['smin']:6.2f}\" PA {r['pa']:5.1f} p99 {r['p99']:8.1f}\"")
