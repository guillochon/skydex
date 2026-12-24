#!/usr/bin/env python3
"""TYC 9020-02110-1: gas disk, H-alpha, tidal signal and giant mass (offline; numpy, scipy, matplotlib)."""
import csv
import pathlib
import sys
import numpy as np
import scipy.sparse as sp
from scipy.optimize import least_squares
from scipy.sparse.linalg import splu

HERE = pathlib.Path(__file__).resolve().parent
C = 299792.458
P, TQ, GAMMA, K1 = 51.7153, -0.3693, -2.42, 80.15  # circular fit to the 24 Gaia velocities
CA = (8498.02, 8542.09, 8662.14)
GRID = np.arange(np.log(8464), np.log(8698), 2.8e-5)


def table(name):
    return list(csv.DictReader((HERE / name).open()))


# ---------- 1. separate the giant from light that does not follow it ----------
def epochs():
    f, e = (np.genfromtxt(HERE / n, delimiter=",", skip_header=1) for n in ("rvs_epoch_flux.csv", "rvs_epoch_error.csv"))
    t = np.array([float(x[1:]) for x in (HERE / "rvs_epoch_flux.csv").open().readline().strip().split(",")[1:]])
    s2 = (1e4 / f[:, 0]) ** 2
    air = f[:, 0] / (1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2))
    keep = (air > 8474) & (air < 8690)
    y, e = f[keep, 1:].T, e[keep, 1:].T
    ok = np.isfinite(y) & (e > 0)
    return np.log(air[keep]), np.where(ok, y, 0), np.where(ok, 1 / np.where(ok, e, 1) ** 2, 0), GAMMA + K1 * np.cos(2 * np.pi * (t - TQ) / P)


def shift(v, x):
    u = (x - v / C - GRID[0]) / (GRID[1] - GRID[0])
    i = np.floor(u).astype(int)
    r = np.arange(len(x))
    return sp.csr_matrix((np.r_[1 - (u - i), u - i], (np.r_[r, r], np.r_[i, i + 1])), shape=(len(x), len(GRID)))


def separate(x, y, w, v1, q, smooth=300.0, single=False):
    """Two spectra: one moves with the giant, one at -q times its velocity."""
    n = len(GRID)
    d2 = sp.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(n - 2, n))
    m = []
    for v in v1:
        a = shift(v, x)
        m.append(a if single else sp.hstack([a, shift(GAMMA - (v - GAMMA) * q, x)]))
    reg = 0.02 * (d2.T @ d2)
    if not single:
        reg = sp.block_diag([reg, smooth * (d2.T @ d2) + sp.identity(n)])
    reg = reg + 1e-6 * sp.identity(reg.shape[0])
    z = (x - x.mean()) / np.ptp(x) * 2
    base = np.c_[np.ones_like(z), z, z * z]
    norm = np.array([np.median(a[b > 0]) for a, b in zip(y, w)])[:, None] * np.ones((1, len(x)))
    for it in range(3):
        h, r = reg, 0
        for j in range(len(v1)):
            h = h + m[j].T @ sp.diags(w[j] * norm[j] ** 2) @ m[j]
            r = r + m[j].T @ (w[j] * norm[j] * y[j])
        p = splu(h.tocsc()).solve(r)
        chi = 0
        for j in range(len(v1)):
            mod = m[j] @ p
            chi += (((y[j] - norm[j] * mod) ** 2) * w[j]).sum()
            if it < 2:
                s = np.sqrt(w[j])
                norm[j] = base @ np.linalg.lstsq(base * (mod * s)[:, None], y[j] * s, rcond=None)[0]
    return p[:n], (None if single else p[n:]), chi


def profile(s):
    v = np.arange(-600, 601, 10.0)
    out = []
    for line in CA:
        a = np.interp(v, (np.exp(GRID) / line - 1) * C, s)
        k = (np.abs(v) > 300) & (np.abs(v) < 450)
        out.append(a - np.polyval(np.polyfit(v[k], a[k], 1), v))
    return v, np.array(out)


# ---------- 2. tidal signal ----------
def harmonics(t, m, base):
    x = 2 * np.pi * (t - TQ) / P
    a = np.c_[base, np.cos(x), np.sin(x), np.cos(2 * x), np.sin(2 * x)]
    k = np.ones(len(t), bool)
    for _ in range(4):
        p = np.linalg.lstsq(a[k], m[k], rcond=None)[0]
        r = m - a @ p
        k = np.abs(r) < 4 * 1.48 * np.median(np.abs(r[k]))
    e = np.sqrt(np.diag(np.linalg.inv(a[k].T @ a[k]))) * r[k].std()
    return np.hypot(*p[-2:]), e[-2], p[-2], m - a[:, :-4] @ p[:-4], k


# ---------- 3. mass of the giant from the tidal amplitude ----------
def masses(light, seed=1, n=600000, amp=16.0, eamp=0.7):
    r = np.random.default_rng(seed)
    teff, plx, ag = r.normal(7000, 250, n), r.normal(0.5343, 0.0105, n) + r.uniform(0, 0.06, n), r.normal(2.07, 0.17, n)
    hid = np.clip(r.normal(light, 0.04, n), 0, 0.6) if light else np.zeros(n)
    mg = 11.535 + 5 * np.log10(plx / 100) - ag - 2.5 * np.log10(1 - hid)
    rad = np.sqrt(10 ** (0.4 * (4.74 - mg - r.normal(0.05, 0.05, n)))) * (5772 / teff) ** 2
    inc = np.radians(np.clip(r.normal(64.3, 3.3, n), 45, 85))
    f = 1.0361e-7 * r.normal(80.1, 0.5, n) ** 3 * P / np.sin(inc) ** 3
    m1 = 10 ** r.uniform(-1, 1.1, n)
    m2 = f ** (1 / 3) * (m1 + f) ** (2 / 3)
    for _ in range(80):
        m2 = (f * (m1 + m2) ** 2) ** (1 / 3)
    a = ((m1 + m2) * (P / 365.25) ** 2) ** (1 / 3) * 215.03
    limb, x = r.uniform(0.35, 0.55, n), 14388 / (0.62 * teff)
    grav = r.uniform(0.6, 1.0, n) * x * np.exp(x) / (4 * (np.exp(x) - 1))
    pred = 1085.7 * 0.15 * (15 + limb) * (1 + grav) / (3 - limb) * m2 / m1 * (rad / a) ** 3 * np.sin(inc) ** 2 * (1 - hid) * (1 + 5 / 3 * (rad / a) ** 2)
    k = r.random(n) < np.exp(-0.5 * ((pred - amp) / eamp) ** 2)
    return m1, m2, rad, pred, k


def main():
    x, y, w, v1 = epochs()
    qs = np.arange(-0.1, 0.61, 0.05)
    c0 = separate(x, y, w, v1, 0, single=True)[2]
    scale = (w > 0).sum() / c0
    chi = np.array([separate(x, y, w, v1, q)[2] for q in qs]) * scale
    print("velocity ratio q, chi2 - min:", [(round(float(q), 2), int(round(c))) for q, c in zip(qs, chi - chi.min())])
    v, prof = profile(separate(x, y, w, v1, 0.17, smooth=30.0)[1])
    mean = prof.mean(0)
    k = np.abs(v) < 350
    g = lambda p: p[0] * np.exp(-0.5 * ((v[k] - p[1]) / p[2]) ** 2) + p[3] * np.exp(-0.5 * ((v[k] - p[4]) / p[5]) ** 2)
    p = least_squares(lambda q: g(q) - mean[k], [0.08, -120, 50, 0.08, 120, 50]).x
    print("Ca II peaks at %.0f and %+.0f km/s; mean EW %.2f A" % (p[1], p[4], mean[np.abs(v) < 300].sum() * 10 / C * 8570))

    rows = table("asassn_nightly.csv")
    fold = {}
    for band in "gV":
        s = [r for r in rows if r["band"] == band]
        cam = np.array([r["camera"] for r in s])
        good = [c for c in np.unique(cam) if (cam == c).sum() > 25]
        kk = np.isin(cam, good)
        t = np.array([float(r["bjd_minus_2455197.5"]) for r in s])[kk]
        m = np.array([float(r["rel_mmag"]) for r in s])[kk]
        z, yr = (t - t.mean()) / 1000, 2 * np.pi * t / 365.25
        b = np.array([1.0 * (cam[kk] == c) for c in good] + [z * (cam[kk] == c) for c in good] + [z * z, np.cos(yr), np.sin(yr)]).T
        a, e, _, res, ok = harmonics(t, m, b)
        fold[band] = (t[ok], res[ok])
        print("ASAS-SN %s half-period amplitude %.1f +- %.1f mmag (n=%d)" % (band, a, e, ok.sum()))
    s = table("tess_qlp_sap.csv")
    t, sec, m = (np.array([float(r[c]) for r in s]) for c in ("bjd_minus_2455197.5", "sector", "rel_mmag"))
    for deg in (0, 1, 2):
        b = np.array([np.where(sec == u, ((t - t[sec == u].mean()) / 13) ** d, 0) for u in np.unique(sec) for d in range(deg + 1)]).T
        print("TESS, sector polynomial degree %d: %.1f mmag" % (deg, harmonics(t, m, b)[0]))

    post = {}
    for light in (0, 0.15, 0.30):
        m1, m2, rad, pred, k = masses(light)
        post[light] = (m1, pred, k)
        q = lambda a: " / ".join("%.2f" % b for b in np.percentile(a[k], [2.5, 16, 50, 84, 97.5]))
        print("hidden light %.2f: M1 %s; M2 %s; R %s; P(M1>2)=%.4f" % (light, q(m1), q(m2), q(rad), np.mean(m1[k] > 2)))

    if len(sys.argv) < 2:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
    a = ax[0, 0]
    cp = table("caii_profiles.csv")
    vv = np.array([float(r["velocity_kms"]) for r in cp])
    disk = ("2163472539934250496", "5780828175702576384", "6382036220324053376")
    seen = set()
    for c in cp[0]:
        if c in ("velocity_kms", "target"):
            continue
        d = c[8:] in disk
        lab = ("3 binaries that also have weak H-alpha" if d else "7 binaries with normal H-alpha")
        a.plot(vv, 100 * np.array([float(r[c]) for r in cp]), color="#c2570c" if d else "#9aa3ad", lw=1, label=None if lab in seen else lab)
        seen.add(lab)
    a.plot(vv, 100 * np.array([float(r["target"]) for r in cp]), color="#12355b", lw=2.4, label="TYC 9020-02110-1")
    a.set(xlabel="Velocity (km/s)", ylabel="Light not moving with the giant (%)", title="Ca II emission, mean of three lines", ylim=(-14, 21), xlim=(-450, 450))
    a.legend(frameon=False, fontsize=8.5, loc="upper left")
    a = ax[0, 1]
    hc = table("halpha_controls.csv")
    sel = [r for r in hc if float(r["error_nm"]) < 0.0225]
    for grp, col, mk, lab in (("F giant", "#9aa3ad", "o", "F giants"), ("binary", "#c2570c", "s", "binaries tested for Ca II"), ("target", "#12355b", "D", "TYC 9020-02110-1")):
        s = [r for r in sel if r["group"] == grp]
        a.errorbar([float(r["model_nm"]) for r in s], [float(r["halpha_ew_nm"]) for r in s], [float(r["error_nm"]) for r in s], fmt=mk, color=col, ms=9 if grp == "target" else 5, lw=1, label=lab)
    a.plot([0.16, 0.34], [0.16, 0.34], color="k", lw=0.8, ls=":")
    a.set(xlabel="H-alpha absorption expected (nm)", ylabel="H-alpha absorption measured (nm)", title="H-alpha from Gaia low-resolution spectra")
    a.legend(frameon=False, fontsize=8.5, loc="upper left")
    a = ax[1, 0]
    t, m = fold["g"]
    ph = ((t - TQ) / P) % 1
    b = np.floor(ph * 25).astype(int)
    bx, by, be = np.array([(ph[b == j].mean(), np.median(m[b == j]), 1.25 * m[b == j].std() / np.sqrt((b == j).sum())) for j in range(25)]).T
    for o in (0, 1):
        a.errorbar(bx + o, by, be, fmt="o", color="#12355b", ms=4)
    z = np.linspace(0, 2, 300)
    a.plot(z, -19.2 * np.cos(4 * np.pi * z), color="#c2570c", lw=1.2)
    a.invert_yaxis()
    a.set(xlabel="Orbital phase (0 = giant receding fastest)", ylabel="ASAS-SN g change (mmag)", title="Tidal signal from the ground")
    a = ax[1, 1]
    m1, pred, _ = post[0.15]
    e = np.logspace(np.log10(0.25), np.log10(8), 26)
    mid = np.sqrt(e[1:] * e[:-1])
    lo, md, hi = np.array([np.percentile(pred[(m1 > i) & (m1 < j)], [2.5, 50, 97.5]) for i, j in zip(e[:-1], e[1:])]).T
    a.fill_between(mid, lo, hi, color="#cfd8e3", label="95% range")
    a.plot(mid, md, color="#12355b", label="Predicted, 15% hidden light")
    a.axhline(16.0, color="#c2570c", label="Measured (Gaia G)")
    a.axvline(2.86, color="k", lw=0.8, ls=":")
    a.text(2.95, 45, "Gaia catalogue\nmass, 2.9 Suns", fontsize=8.5)
    a.set(xscale="log", yscale="log", xlabel="Mass of the giant (Suns)", ylabel="Tidal amplitude (mmag)", title="The giant must be light", ylim=(0.5, 90))
    a.set_xticks([0.3, 0.5, 1, 2, 4, 8], ["0.3", "0.5", "1", "2", "4", "8"])
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set_yticks([1, 3, 10, 30], ["1", "3", "10", "30"])
    a.legend(frameon=False, fontsize=8.5, loc="lower left")
    fig.tight_layout()
    fig.savefig(sys.argv[1], dpi=110)


if __name__ == "__main__":
    main()
