"""Rebuild the main numbers of the follow-up from the attached tables. Needs numpy; --figure FILE also needs matplotlib.

halpha_profiles.csv      normalised H-alpha profiles (star's rest frame, km/s) and Coelho (2014) LTE models at R = 17000
photometry.csv           ASAS-SN g (nightly, per camera, relative to 18 comparison stars) and Gaia DR4 G, BP, RP
half_period_controls.csv amplitude at P/2 for the target and comparison stars, same fit
line_ew.csv              equivalent widths used for the C and N comparison
"""
import argparse
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
P = 186.234            # d, Gaia DR4
T_RV = 25.0            # BJD-2450000 of an RV maximum (mod P), from the parent's RV table
ap = argparse.ArgumentParser()
ap.add_argument("--figure")
args = ap.parse_args()


def table(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


# 1. H-alpha excess over the model photosphere
ha = table("halpha_profiles.csv")
H = {k: np.array([float(r[k]) for r in ha]) for k in ha[0]}
v = H["v_kms"]
for s in ("BHOI-094", "HD59612"):
    ex = H[s + "_flux"] - H[s + "_model"]
    ex = ex - np.median(ex[(abs(v) > 800) & (abs(v) < 1000)])
    core = abs(v) < 700
    print("%-9s H-alpha excess %.2f A" % (s, np.sum(ex[core]) * 5 / 299792.458 * 6562.8))
    for a, b in ((60, 120), (200, 300)):
        f = H[s + "_flux"]
        print("   flux %d-%d km/s: blue %.3f red %.3f" % (a, b, f[(v < -a) & (v > -b)].mean(), f[(v > a) & (v < b)].mean()))

# 2. Half-period signal
phot = table("photometry.csv")


def fit(prefix):
    r = [x for x in phot if x["series"].startswith(prefix)]
    t = np.array([float(x["bjd_minus_2450000"]) for x in r])
    m = np.array([float(x["rel_mag"]) for x in r])
    c = np.array([x["series"] for x in r])
    k = abs(m - np.median(m)) < 4 * 1.48 * np.median(abs(m - np.median(m)))
    t, m, c = t[k], m[k], c[k]
    x = (t - t.mean()) / 1000
    cams = [y for y in np.unique(c) if (c == y).sum() > 15]
    A = [1.0 * (c == y) for y in cams]
    if prefix.startswith("ASASSN"):
        yr = 2 * np.pi * t / 365.25
        A += [x * (c == y) for y in cams] + [x**2, x**3, np.cos(yr), np.sin(yr)]
    else:
        A += [x, x**2]
    n = len(A)
    for h in (1, 2):
        A += [np.cos(2 * np.pi * h * (t - T_RV) / P), np.sin(2 * np.pi * h * (t - T_RV) / P)]
    A = np.array(A).T
    ok = np.isin(c, cams)
    t, m, A = t[ok], m[ok], A[ok]
    p = np.linalg.lstsq(A, m, rcond=None)[0]
    res = m - A @ p
    err = res.std() * np.sqrt(np.linalg.pinv(A.T @ A)[-1, -1])
    clean = m - A[:, :n] @ p[:n]
    return np.hypot(*p[-2:]) * 1e3, -p[-2] * 1e3, err * 1e3, t, clean


F = {}
for lab in ("GaiaDR4_g", "GaiaDR4_bp", "GaiaDR4_rp", "ASASSN_g"):
    F[lab] = fit(lab)
    print("%-11s P/2 amplitude %.2f mmag; part with maxima at the RV extremes %.2f +- %.2f" % ((lab,) + F[lab][:3]))
ctl = table("half_period_controls.csv")
C = {}
for s in ("GaiaDR4_G", "ASASSN_g"):
    tgt = [float(r["amp_half_period_mmag"]) for r in ctl if r["survey"] == s and r["is_target"] == "True"][0]
    oth = np.array([float(r["amp_half_period_mmag"]) for r in ctl if r["survey"] == s and r["is_target"] != "True"])
    C[s] = (tgt, oth)
    print("%-9s target %.2f, %d comparison stars: median %.2f, largest %.2f" % (s, tgt, len(oth), np.median(oth), oth.max()))

# 3. Visible-star mass from the tidal amplitude (Monte Carlo)
rng = np.random.default_rng(4)
N = 200000


def tidal_mass(beta):
    T = rng.normal(8300, 350, N)
    d = rng.normal(3.68, 0.17, N)
    AG = rng.normal(2.35, 0.25, N)
    MG = 11.725 - 5 * np.log10(d * 100) - AG - 2.5 * np.log10(1 - beta)
    R = np.sqrt(10 ** (0.4 * (4.74 - MG - 0.02))) * (5772 / T) ** 2
    K = rng.normal(58.2, 1.3, N)
    inc = np.radians(np.clip(rng.normal(79, 2.5, N), 70, 90))
    f = 1.0361e-7 * K**3 * P / np.sin(inc) ** 3
    M1 = 10 ** rng.uniform(-0.5, 1.1, N)
    M2 = f ** (1 / 3) * M1 ** (2 / 3)
    for _ in range(60):
        M2 = (f * (M1 + M2) ** 2) ** (1 / 3)
    a = ((M1 + M2) * (P / 365.25) ** 2) ** (1 / 3) * 215.03
    X = 14388 / (0.62 * T)
    y = 0.25 * X * np.exp(X) / (np.exp(X) - 1)
    alpha = 0.15 * 15.45 * (1 + y) / 2.55
    amp = 1085.7 * alpha * M2 / M1 * (R / a) ** 3 * np.sin(inc) ** 2 * (1 - beta)
    k = rng.random(N) < np.exp(-0.5 * ((amp - rng.normal(1.8, 0.3, N)) / 0.05) ** 2)
    q = np.percentile(M1[k], [2.5, 16, 50, 84, 97.5])
    print("companion light %2.0f%%: M1 = %.1f [%.1f-%.1f], 95%% %.1f-%.1f; M2 = %.1f Msun; R = %.0f Rsun; P(M1 > 4.8) = %.2f"
          % (100 * beta, q[2], q[1], q[3], q[0], q[4], np.median(M2[k]), np.median(R[k]), np.mean(M1[k] > 4.8)))


tidal_mass(0.0)
tidal_mass(0.1)

if args.figure:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    INK, MUT, BLUE, ORG = "#191919", "#666666", "#257de0", "#f47230"
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#bbbbbb", "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUT, "ytick.color": MUT, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.6), gridspec_kw={"width_ratios": [1.25, 1.1, 0.8]})
    for j, s in enumerate(("BHOI-094", "HD59612")):
        off = -0.62 * j
        ax[0].plot(v, H[s + "_model"] + off, color="#9a9a9a", lw=2, label="Model photosphere" if j == 0 else None)
        ax[0].plot(v, H[s + "_flux"] + off, color=BLUE, lw=2, label="Observed" if j == 0 else None)
        ax[0].fill_between(v, H[s + "_model"] + off, H[s + "_flux"] + off, where=(abs(v) < 500) & (H[s + "_flux"] > H[s + "_model"]),
                           color=BLUE, alpha=0.18, lw=0, label="Extra light" if j == 0 else None)
        ax[0].text(-1080, 1.03 + off, ["BHOI-094", "HD 59612 (A6 Ib)"][j])
    ax[0].set(xlim=(-1100, 1100), ylim=(-0.5, 1.32), xlabel="Velocity from the visible star's H-alpha (km/s)", ylabel="Relative flux (offset)")
    ax[0].set_title("H-alpha is partly filled in", loc="left", fontsize=11)
    ax[0].legend(frameon=False, fontsize=9, loc="upper right", ncol=3, columnspacing=1, handlelength=1.4)
    nb = 10
    for lab, col, name, mk in (("GaiaDR4_g", BLUE, "Gaia G, 2014-2020", "o"), ("ASASSN_g", ORG, "ASAS-SN g, 2018-2026", "s")):
        amp, al, er, t, m = F[lab]
        ph = ((t - T_RV) / (P / 2)) % 1
        b = (ph * nb).astype(int)
        x = np.array([(i + 0.5) / nb for i in range(nb)])
        y = np.array([m[b == i].mean() for i in range(nb)]) * 1e3
        e = np.array([m[b == i].std() / np.sqrt((b == i).sum()) for i in range(nb)]) * 1e3
        sh = -0.008 if mk == "o" else 0.008
        ax[1].errorbar(np.r_[x, x + 1] + sh, np.r_[y, y], np.r_[e, e], fmt=mk, ms=7, color=col, mec="white", mew=1, lw=1.2, label=name)
    xx = np.linspace(0, 2, 200)
    ax[1].plot(xx, -1.8 * np.cos(2 * np.pi * xx), color="#9a9a9a", lw=2, zorder=0, label="Tidal shape, 1.8 mmag")
    ax[1].set(xlabel="Half-orbits since maximum radial velocity", ylabel="Brightness change (mmag, brighter up)", ylim=(6.5, -7.5), xlim=(0, 2))
    ax[1].set_title("Same signal in two surveys", loc="left", fontsize=11)
    ax[1].legend(frameon=False, fontsize=9, loc="upper right")
    for i, (s, col) in enumerate((("GaiaDR4_G", BLUE), ("ASASSN_g", ORG))):
        tgt, oth = C[s]
        ax[2].scatter(i + rng.uniform(-0.12, 0.12, len(oth)), oth, s=26, color="#b5b5b5", edgecolor="white", lw=0.6)
        ax[2].scatter([i], [tgt], s=110, color=col, edgecolor="white", lw=1.5, zorder=3)
        ax[2].text(i + 0.12, tgt, "BHOI-094", va="center")
    ax[2].set(xticks=[0, 1], xticklabels=["Gaia G", "ASAS-SN g"], xlim=(-0.4, 1.65), ylim=(0, 3), ylabel="Amplitude at half the orbital period (mmag)")
    ax[2].set_title("Comparison stars (grey)", loc="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(args.figure, dpi=100, pil_kwargs={"quality": 88} if args.figure.endswith("webp") else None)
