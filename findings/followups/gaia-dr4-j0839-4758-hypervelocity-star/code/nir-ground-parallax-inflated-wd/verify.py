#!/usr/bin/env python3
"""Reproduce the main numbers of this follow-up from the bundled tables (needs numpy)."""
import csv, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__))


def tab(n):
    r = list(csv.DictReader(open(os.path.join(H, n))))
    return {k: np.array([x[k] for x in r]) for k in r[0]}


# 1. J, H, Ks from inverse-variance means of the forced fluxes
t = tab("nir_epochs.csv")
mag, err = {}, {}
for b in ("J", "H", "Ks"):
    k = t["band"] == b
    f, e = t["flux_nmgy_vega"][k].astype(float), t["flux_err"][k].astype(float)
    F, s = np.sum(f / e**2) / np.sum(1 / e**2), np.sum(1 / e**2) ** -0.5
    mag[b], err[b] = 22.5 - 2.5 * np.log10(F), 1.0857 * s / F
    print(f"{b}: {mag[b]:.3f} +- {err[b]:.3f}  S/N {F/s:.1f}  frames {k.sum()}")

# 2. Template test. A_X/A_V from Wang & Chen (2019) with a small colour term for Gaia bands
G, BR, eBR, floor = 20.121, 1.607, 0.09, 0.03
R = dict(J=0.243, H=0.131, Ks=0.078)
T1, T2 = tab("templates_disc.csv"), tab("templates_halo_wd.csv")
T = {k: np.r_[T1[k], T2[k]] for k in T1}
typ = T.pop("type")
T = {k: v.astype(float) for k, v in T.items()}
br, MG = T["BP"] - T["RP"], T["G"] + 5 * np.log10(T["parallax"] / 100)
kG, kBR = 0.789 - 0.06 * (br - 0.8), 0.413 - 0.04 * (br - 0.8)


def chi2(av):
    c = ((br + av * kBR - BR) / eBR) ** 2
    for b in R:
        d = T["G"] - T[b] + av * (kG - R[b]) - (G - mag[b])
        c = c + d**2 / (err[b] ** 2 + floor**2 + np.nan_to_num(T["e" + b], nan=0.03) ** 2)
    return c


free = np.min([chi2(a) for a in np.linspace(0, 2.2, 45)], 0)
# dust tied to the parent's Gaia sightline curve (median A_G against distance)
lk, ag0 = np.log10([0.35, 0.65, 1, 1.5, 2.15, 3.2, 6]), np.array([0.48, 0.62, 0.75, 0.81, 0.85, 1.09, 1.5])
for scale in (0.7, 1.0, 1.3):
    d = np.ones(len(br))
    for _ in range(40):
        ag = scale * np.where(d < 0.35, 0.48 * d / 0.35, np.interp(np.log10(d), lk, ag0))
        d = 0.5 * d + 0.5 * 10 ** ((G - MG - ag) / 5 - 2)
    c = chi2(ag / kG)
    for n in ("disc", "halo", "wd"):
        k = np.where(typ == n)[0]
        j = k[np.argmin(c[k])]
        print(f"dust x{scale} {n:5s} N={len(k)} best chi2 {c[j]:.1f} at {d[j]:.2f} kpc, 4.74*mu*d = {4.74*189.88*d[j]:.0f} km/s;"
              f" free-dust best {free[k].min():.1f}")
for name, dist, av in (("bound limit", 0.616, 0.80), ("3-sigma floor", 1.03, 0.95), ("1.5 kpc", 1.5, 1.03)):
    k = (typ == "wd") & (chi2(av) < 16)
    M = G - av * (0.789 - 0.06 * 0.35) - 5 * np.log10(dist * 100)
    x = np.median(MG[k]) - M
    print(f"{name}: M_G {M:.1f}; white dwarfs of this colour have median M_G {np.median(MG[k]):.1f} -> {x:.1f} mag, radius x{10**(0.2*x):.0f}")

# 3. Ground-only parallax and proper-motion residual
a = {k: (v if k == "image" else v.astype(float)) for k, v in tab("ground_astrometry.csv").items()}
k = np.isfinite(a["off_E_mas"])
t0 = (a["mjd"][k] - 51544.5) / 365.25 + 2000 - 2018.3
o, z = np.ones(k.sum()), np.zeros(k.sum())
A = np.r_[np.c_[o, z, t0, z, a["plx_factor_E"][k]], np.c_[z, o, z, t0, a["plx_factor_N"][k]]]
y, s = np.r_[a["off_E_mas"][k], a["off_N_mas"][k]], np.r_[a["field_sd_E"][k], a["field_sd_N"][k]]


def solve(plx=None):
    B, v = (A, y) if plx is None else (A[:, :4], y - A[:, 4] * plx)
    p = np.linalg.lstsq(B / s[:, None], v / s, rcond=None)[0]
    return p, np.sum(((v - B @ p) / s) ** 2)


p, c = solve()
q = tab("parallax_controls.csv")
v = np.array([q[n].astype(float) for n in ("ground_dpmE", "ground_dpmN", "ground_plx")])
sd = 1.4826 * np.median(np.abs(v - np.median(v, 1)[:, None]), 1)
print(f"{k.sum()} images, {v.shape[1]} control stars; chi2 {c:.1f}")
print("pm minus Gaia E,N %.1f %.1f, parallax %.1f mas; control-star scatter %.1f %.1f %.1f" % (*p[2:], *sd))
c0 = solve(0.15)[1]
for w in (11.3, 12.5, 14.2):
    print(f"parallax {w}: {(w - p[4]) / sd[2]:.1f} sigma; delta chi2 against 0.15 mas = {solve(w)[1] - c0:.1f}")
