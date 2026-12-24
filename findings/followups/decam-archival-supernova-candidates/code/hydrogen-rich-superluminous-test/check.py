"""Recompute the main numbers of this follow-up from the attached tables. Needs Python 3 and numpy."""
import csv, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Z = 0.373
H, C, K, SB = 6.62607e-27, 2.99792e10, 1.380649e-16, 5.67037e-5
# effective wavelength (A), width (A), Galactic extinction (mag)
BAND = {"DECam g": (4730, 1300, 0.108), "DECam r": (6420, 1450, 0.073), "DECam i": (7840, 1470, 0.054),
        "DECam z": (9260, 1500, 0.041), "Pan-STARRS r": (6170, 1390, 0.076), "Pan-STARRS i": (7520, 1290, 0.057),
        "VST r": (6300, 1300, 0.075), "Gaia G": (6400, 4000, 0.073)}


def table(name):
    return list(csv.DictReader(open(os.path.join(HERE, name), encoding="utf-8")))


def distance_cm(z):
    """Luminosity distance, flat universe, H0 = 67.66, matter 0.3097."""
    x = np.linspace(0, z, 4001)
    y = 1 / np.sqrt(0.3097 * (1 + x) ** 3 + 0.6903)
    return (1 + z) * 299792.458 / 67.66 * np.sum((y[1:] + y[:-1]) / 2 * np.diff(x)) * 3.0857e24


def black_body(band, temp, radius, z):
    """Flux in nanomaggies (AB zero point 22.5), averaged over a box filter."""
    l0, width, ext = BAND[band]
    nu = C / (np.linspace(l0 - width / 2, l0 + width / 2, 9) * 1e-8) * (1 + z)
    f = np.pi * 2 * H * nu ** 3 / C ** 2 / np.expm1(H * nu / K / temp) * (radius / distance_cm(z)) ** 2 * (1 + z)
    return f.mean() / 3.631e-29 * 10 ** (-0.4 * ext)


def fit(rows, z=Z):
    """Grid in temperature, best radius solved directly."""
    f = np.array([r[2] for r in rows])
    e = np.hypot([r[3] for r in rows], 0.04 * f)
    best = (1e99,)
    for t in np.geomspace(3000, 60000, 1500):
        m = np.array([black_body(r[1], t, 1e15, z) for r in rows])
        a = np.sum(m * f / e ** 2) / np.sum(m * m / e ** 2)
        c = np.sum(((f - a * m) / e) ** 2)
        if c < best[0]:
            best = (c, t, 1e15 * a ** 0.5)
    _, t, r = best
    return t, r, 4 * np.pi * r * r * SB * t ** 4


LC = [(float(r["mjd"]), r["band"], float(r["flux_nanomaggy"]), float(r["error_nanomaggy"]), r["season"])
      for r in table("lightcurve.csv")]
DM = 5 * np.log10(distance_cm(Z) / 3.0857e18 / 10)

print("Galaxy redshift from the SPHEREx spectrum and griz")
rows = table("redshift_scan.csv")
zz = np.array([float(r["redshift"]) for r in rows])
for col, n in (("chi2_spherex_griz", 83), ("chi2_spherex_only", 79)):
    c = np.array([float(r[col]) for r in rows])
    p = np.exp(-0.5 * (c - c.min()) * min(1, (n - 6) / c.min()))
    q = np.interp([0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(p) / p.sum(), zz)
    print(f"  {col}: chi2 {c.min():.0f}, median {q[2]:.3f}, 68% {q[1]:.3f}-{q[3]:.3f}, 95% {q[0]:.3f}-{q[4]:.3f}")

print("Black-body fits")
windows = [(56924, 56925), (56930, 56931), (56963, 56965), (56989, 56993), (57002, 57009)]
day, rad = [], []
for a, b in windows:
    w = [r for r in LC if a < r[0] < b]
    t, r, lum = fit(w)
    day.append(np.mean([x[0] for x in w]))
    rad.append(r)
    print(f"  MJD {day[-1]:.1f}: {t:6.0f} K, {r / 1e15:.2f}e15 cm, {lum / 1e43:.1f}e43 erg/s, {len(w)} points")

err = np.array([0.15, 0.17, 0.90, 0.40]) * 1e15
day, rad = np.array(day[:4]), np.array(rad[:4])
w = 1 / np.hypot(err, 0.05 * rad)
A = np.c_[(day - 56924) / (1 + Z) * 86400, np.ones(4)]
slope, zero = np.linalg.lstsq(A * w[:, None], rad * w, rcond=None)[0]
sig = np.linalg.inv((A * w[:, None]).T @ (A * w[:, None]))[0, 0] ** 0.5
print(f"  straight line: {slope / 1e5:.0f} +- {sig / 1e5:.0f} km/s, zero radius at MJD {56924 - zero / slope / 86400 * (1 + Z):.1f}")

print("Fading, rest-frame magnitudes per day")
for bands, a, b in ((("DECam g",), 56989, 57100), (("DECam i", "Pan-STARRS i"), 56964, 57100)):
    x = [(r[0] / (1 + Z), 22.5 - 2.5 * np.log10(r[2]) - BAND[r[1]][2], 1.086 * np.hypot(r[3] / r[2], 0.03))
         for r in LC if r[1] in bands and a < r[0] < b]
    t, m, e = np.array(x).T
    print(f"  {bands[0][-1]}: {np.polyfit(t - t[0], m, 1, w=1 / e)[0]:.4f}")

print("Peak and late light")
r = next(x for x in LC if x[1] == "Pan-STARRS r" and 56943 < x[0] < 56944)
print(f"  13 Oct 2014: r = {22.5 - 2.5 * np.log10(r[2]):.2f}, absolute {22.5 - 2.5 * np.log10(r[2]) - BAND[r[1]][2] - DM + 2.5 * np.log10(1 + Z):.2f}")
for mjd, band, err in ((57373.248, "DECam r", 0.093), (57431.086, "DECam z", 0.35)):
    f = next(x[2] for x in LC if x[0] == mjd)
    l0, _, ext = BAND[band]
    lum = f * 3.631e-29 * 10 ** (0.4 * ext) * C / (l0 * 1e-8) * 4 * np.pi * distance_cm(Z) ** 2
    print(f"  {band} MJD {mjd}: {f:.2f} +- {err:.2f} nanomaggy, {f / err:.1f} sigma, nu L_nu {lum:.1e} erg/s, "
          f"rest day {(mjd - 56902.7) / (1 + Z):.0f}")

print("MOSFiT fits: ln evidence, best chi2 with 5% model error")
for r in table("mosfit_results.csv"):
    print(f"  {r['model']:26s} seed {r['seed']}: {float(r['ln_evidence']):7.1f} +- {float(r['ln_evidence_error']):.1f}, "
          f"chi2 {float(r['chi2']):.0f} for {r['points']} points")
