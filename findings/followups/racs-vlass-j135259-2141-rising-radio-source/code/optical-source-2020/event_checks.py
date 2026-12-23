"""Shape of the 2020-02-10 source and the odds that it is an unrelated asteroid.

Usage: python event_checks.py WORKDIR  (after decam_diff.py). Writes event_checks.json.
"""
import json, os, sys, warnings
import numpy as np, requests
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
OUT, PX, FWHM, FLUX, NIMG = os.path.dirname(os.path.abspath(__file__)), 0.262, 1.01, 2.79, 33
RA, DEC, JD = 208.247022, -21.693183, 2458889.7505      # mid-exposure


def fit(im, x0=30, y0=30, h=7, s0=1.6):
    z = im[y0 - h:y0 + h + 1, x0 - h:x0 + h + 1]
    Y, X = np.mgrid[-h:h + 1, -h:h + 1]

    def m(p):
        c, s = np.cos(p[5]), np.sin(p[5])
        a, b = (X - p[1]) * c + (Y - p[2]) * s, -(X - p[1]) * s + (Y - p[2]) * c
        return (p[0] * np.exp(-a ** 2 / 2 / p[3] ** 2 - b ** 2 / 2 / p[4] ** 2) + p[6] - z).ravel()
    lo, hi = [0, -3, -3, .5, .5, -10, -9], [99, 3, 3, 6, 6, 10, 9]
    p = min((least_squares(m, [max(z.max(), 1e-3), 0, 0, s0 * 1.2, s0, t, 0], bounds=(lo, hi)) for t in (0, .8, 1.6, 2.4)), key=lambda r: r.cost).x
    return max(p[3], p[4]) * 2.355 * PX, min(p[3], p[4]) * 2.355 * PX


def main(work):
    d = np.load(work + "/cut.npy")[2]
    ev = fit(d)
    s = FWHM / 2.355 / PX
    yy, xx = np.indices(d.shape)
    inj = np.array([fit(d + FLUX / (2 * np.pi * s ** 2) * np.exp(-((xx - x - .2) ** 2 + (yy - y + .3) ** 2) / 2 / s ** 2), x, y)
                    for y in range(9, 52, 3) for x in range(9, 52, 3) if np.hypot(x - 30, y - 30) > 14])
    fn = work + "/skybot.txt"                           # cached reply; the service is slow at times
    if not os.path.exists(fn):
        r = requests.get("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php", timeout=300,
                         params={"EPOCH": JD, "RA": RA, "DEC": DEC, "SR": 1.0, "EPLIM": 90, "-loc": "W84", "-observer": "W84", "-output": "basic", "-mime": "text"})
        r.raise_for_status()
        open(fn, "w").write(r.text)
    L = [q.split("|") for q in open(fn).read().splitlines() if q and q[0] != "#"]
    V, sep, rate = (np.array(q) for q in ([float(q[5]) for q in L], [float(q[7]) for q in L], [np.hypot(float(q[8]), float(q[9])) for q in L]))
    k = (V > 21) & (V < 22.8)
    n = k.sum() / np.pi
    res = dict(fwhm_major_minor=[round(float(v), 2) for v in ev], injected_major_16_50_84=[round(float(v), 2) for v in np.percentile(inj[:, 0], [16, 50, 84])],
               n_injected=len(inj), injected_as_elongated=round(float((inj[:, 0] >= ev[0]).mean()), 2),
               known_asteroids_within_1deg=len(L), nearest_arcsec=round(float(sep.min()), 1), per_deg2_V21_22p8=round(float(n), 1),
               median_trail_arcsec=round(float(np.median(rate[k]) * 123 / 3600), 2), expected_within_0p15_arcsec_any_image=float(f"{NIMG * n * np.pi * (.15 / 3600) ** 2:.1e}"))
    print(json.dumps(res, indent=1))
    json.dump(res, open(OUT + "/event_checks.json", "w", newline="\n"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
