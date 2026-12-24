#!/usr/bin/env python3
"""Recompute the follow-up numbers for FIRST J0911+5158 from the tables here. Needs numpy."""
import csv
from pathlib import Path
import numpy as np

H = Path(__file__).resolve().parent
rows = lambda n: list(csv.DictReader(open(H / n, encoding="utf-8")))
DL = 259.24  # Mpc, H0=70, Om=0.3, z=0.05798
CM = DL * 3.0857e24

# 1. NVSS flux at the FIRST position against compact FIRST sources in the same image
c = [{k: float(v) for k, v in r.items()} for r in rows("nvss_controls.csv")]
is_t = lambda r: abs(r["ra"] - 137.791404) < 6e-4
t = next(r for r in c if is_t(r))
q = np.array([r["ratio"] for r in c if not is_t(r)])
sd = 1.4826 * np.median(abs(q - np.median(q)))
print(f"NVSS {t['nvss_fit_mjy']:.2f} mJy, FIRST {t['first_int_mjy']:.2f} mJy, ratio {t['ratio']:.2f}")
print(f"controls: n={len(q)}, median {np.median(q):.2f}, scatter {sd:.3f}, range {q.min():.2f}-{q.max():.2f}")

# 2. ROSAT soft photons at the host, 1990 and 1992 (PI 11-41 soft, 52-201 hard)
ph = [(r["epoch"], np.hypot(float(r["dra_arcmin"]), float(r["ddec_arcmin"])), int(r["pi_channel"])) for r in rows("rosat_photons.csv")]
EXP = {"1990": (301.85, 302.59), "1992": (1444.54, 1020.90)}  # s at host, mean in the 5-14 arcmin ring

def count(ep, lo, hi, ap):
    r = np.array([x[1] for x in ph if x[0] == ep and lo <= x[2] <= hi])
    at, ring = EXP[ep]
    return int((r < ap).sum()), ((r > 5) & (r < 14)).sum() * ap**2 * at / ((14**2 - 5**2) * ring)

def fade(n1, b1, n2, b2, psf):
    r, K = np.linspace(1e-4, .2, 2000), np.linspace(0, 1.5, 301)
    ll = lambda n, m: n * np.log(m) - m
    P = np.array([np.max(ll(n1, b1 + r * 301.85) + ll(n2, b2 + r * k * psf * 1444.54)) for k in K])
    return K[P.argmax()], np.sqrt(2 * (P.max() - P[200]))

for ap in (1.5, 2.0, 3.0):
    n1, b1 = count("1990", 11, 41, ap); n2, b2 = count("1992", 11, 41, ap); h, bh = count("1990", 52, 201, ap)
    f = [fade(n1, b1, n2, b2, p) for p in (1, .8, .6)]
    print(f"r<{ap}': 1990 soft {n1} (bkg {b1:.1f}), hard {h} (bkg {bh:.1f}); 1992 soft {n2} (bkg {b2:.1f}); "
          f"1992/1990 rate {f[0][0]:.2f}; steady source rejected at " + "/".join(f"{x[1]:.1f}" for x in f) + " sigma for PSF ratio 1/0.8/0.6")

# 3. Chance match with a 2RXS source at |b| > 30 deg (north): counts in 10313 deg^2
for lab, n in (("likelihood >= 15", 12066), ("likelihood >= 15 and HR1 <= -0.8", 820)):
    print(f"chance of 2RXS source, {lab}, within 41.8 arcsec: {n / 10313.25 * np.pi * (41.8 / 3600) ** 2:.1e}")

# 4. VLASS average, fade, rise, energy
v = [(float(r["value"]), float(r["error"])) for r in rows("history.csv") if r["survey"].startswith("VLASS")]
w = np.array([1 / e**2 for _, e in v]); m = (w * [x for x, _ in v]).sum() / w.sum(); e = w.sum() ** -.5
print(f"VLASS mean {m:.3f} +- {e:.3f} mJy; fade at 1.4 GHz (index -0.7) > {11.12 / (3 * e * (1.4 / 3) ** -.7):.0f}")
print(f"rise index from 1990.79: {np.log(t['first_int_mjy'] / t['nvss_fit_mjy']) / np.log((1997.334 - 1990.79) / (1993.874 - 1990.79)):.2f}")
lum = 4 * np.pi * CM**2 * 1e-26
print(f"L(1.4 GHz) 1997 {11.12 * lum:.2e} erg/s/Hz; X-ray L(0.1-2.4 keV) {.0644 * 3e-12 * 4 * np.pi * CM**2:.1e} erg/s for 3e-12 erg/cm2/ct")
for nu in (1.4, .7):  # Chevalier (1998) equipartition for p = 3, filling 0.5
    R = 8.8e15 * (.0111) ** (9 / 19) * DL ** (18 / 19) * 5 / nu
    B = .58 * (.0111) ** (-2 / 19) * DL ** (-4 / 19) * nu / 5
    print(f"peak at {nu} GHz: R {R:.1e} cm, energy {B**2 / 8 / np.pi * 3 * .5 * 4 / 3 * np.pi * R**3:.1e} erg, mean speed since 1990.79 {R / 9.46e17 / 6.54:.2f} c")
ha, eh = 2.62e-17, .84e-17
print(f"H-alpha SFR {ha * 4 * np.pi * CM**2 * 5.4e-42:.1e}, 3-sigma upper {(ha + 3 * eh) * 4 * np.pi * CM**2 * 5.4e-42:.1e} Msun/yr in the fibre")
