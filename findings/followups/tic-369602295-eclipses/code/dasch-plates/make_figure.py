"""Figure for the DASCH eclipse search of TYC 8036-594-1. Reads the outputs of dasch_eclipse_search.py.

Run: python make_figure.py [output.png]
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from astropy.table import Table  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    HERE, "..", "..", "assets", "dasch-plates", "dasch_eclipse_search.png")

BLUE, ORANGE, GRAY, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False})

PROF_DT = np.array([0.0, 0.5, 0.75, 1.0, 1.25])
PROF_DEPTH = np.array([0.14664, 0.09838, 0.05381, 0.01379, 0.0])


def tmpl(dt):
    return -2.5 * np.log10(1 - np.interp(np.abs(dt), PROF_DT, PROF_DEPTH, right=0.0))


R = json.load(open(os.path.join(HERE, "results.json")))
tg = Table.read(os.path.join(HERE, "dasch_target.csv"))
cp = Table.read(os.path.join(HERE, "dasch_comparisons.csv"))
ps = Table.read(os.path.join(HERE, "period_scan.csv"))
eph = R["ephemeris"]
T0, P0, sP, sT0, cov = eph["T0"], eph["P"], eph["sig_P"], eph["sig_T0"], eph["cov_T0P"]
col = "resid" if R["main_residual"] == "series" else "dresid"

fig, ax = plt.subplots(2, 2, figsize=(10, 7.2))

# (a) light curve
a = ax[0, 0]
a.scatter(tg["year"], tg[col], s=6, color=BLUE, alpha=0.6, lw=0, label=f"TYC 8036-594-1 ({len(tg)} plates)")
a.axhline(R["template"]["depth_mag_center"], color=ORANGE, lw=1.5, ls="--", label="eclipse depth (0.17 mag)")
a.set_ylim(0.6, -0.6)
a.set_xlabel("Year")
a.set_ylabel("DASCH B residual (mag, fainter down)")
a.set_title(f"(a) DASCH plates, scatter {R['target']['scatter_series_resid']:.3f} mag", loc="left", fontsize=9)
a.legend(loc="lower left", frameon=False, fontsize=8)

# (b) timing uncertainty vs year
b = ax[0, 1]
yrs = np.linspace(1888, 1992, 200)
E = (yrs - 2020.66) * 365.25 / P0
st = np.sqrt(sT0**2 + (E * sP) ** 2 + 2 * E * cov)
b.plot(yrs, st, color=BLUE, lw=2, label="1σ uncertainty of predicted mid-eclipse")
b.axhline(0.5, color=ORANGE, lw=1.5, ls="--", label="half-width where depth > 0.1 mag")
b.set_xlabel("Year")
b.set_ylabel("Days")
b.set_ylim(0, 2.4)
b.set_title(f"(b) Ephemeris back-projected {-eph['E_range_plates'][0]} to {-eph['E_range_plates'][1]} cycles",
            loc="left", fontsize=9)
b.legend(loc="upper right", frameon=False, fontsize=8)
ie = Table.read(os.path.join(HERE, "in_eclipse_plates.csv"))
b.plot(tg["year"], np.full(len(tg), 0.06), "|", color=GRAY, ms=6)
b.text(1890, 0.12, "plate epochs", color=INK2, fontsize=8)

# (c) A(P)
c = ax[1, 0]
P = np.asarray(ps["P_d"])
A = np.asarray(ps["A"], float)
sA = np.asarray(ps["sigA"], float)
ok = np.isfinite(A) & np.isfinite(sA) & (sA < 5)
lo, hi = P0 - 3.5 * sP, P0 + 3.5 * sP
w = (P > lo) & (P < hi)
c.axvspan(P0 - 3 * sP, P0 + 3 * sP, color="#efefef", lw=0, label="ASAS-SN+TESS 3σ period range")
for iv in R["excluded_intervals_in_3sig"]:
    c.axvspan(*iv["P_range"], color=ORANGE, alpha=0.25, lw=0)
c.fill_between(P[w], np.where(ok[w], A[w] - sA[w], np.nan), np.where(ok[w], A[w] + sA[w], np.nan),
               color=BLUE, alpha=0.3, lw=0, step="mid")
c.plot(P[w], np.where(ok[w], A[w], np.nan), color=BLUE, lw=1.2, drawstyle="steps-mid", label="fitted depth scale A ± 1σ")
c.axhline(1, color=ORANGE, lw=1.5, ls="--", label="A = 1: eclipse as seen by TESS")
c.axhline(0, color=INK2, lw=0.8)
c.axvline(P0, color=INK2, lw=0.8, ls=":")
c.set_xlim(lo, hi)
c.ticklabel_format(axis="x", useOffset=False)
c.set_ylim(-3, 4)
c.set_xlabel("Trial period (d)")
c.set_ylabel("Depth scale A")
c.set_title("(c) Period scan; orange bands = excluded at >3σ", loc="left", fontsize=9)
c.legend(loc="upper left", frameon=False, fontsize=7.5)

# (d) plates at the best-covered excluded period
d = ax[1, 1]
iv = R["excluded_intervals_in_3sig"][0]
Pc = 0.5 * sum(iv["P_range"])
bt = np.asarray(tg["btjd"])
Ec = np.round((bt - T0) / Pc)
dt = bt - (T0 + Pc * Ec)
m = np.abs(dt) < 6
xx = np.linspace(-6, 6, 400)
d.plot(xx, tmpl(xx), color=ORANGE, lw=1.5, ls="--", label="expected eclipse (TESS shape)")
btc = np.asarray(cp["btjd"])
dtc = btc - (T0 + Pc * np.round((btc - T0) / Pc))
mc = np.abs(dtc) < 6
d.scatter(dtc[mc], cp[col][mc], s=10, color=GRAY, lw=0, label="10 comparison stars")
d.scatter(dt[m], tg[col][m], s=28, color=BLUE, edgecolor="white", lw=0.8, zorder=3, label="TYC 8036-594-1")
for p in iv["plates"]:
    k = iv["plates"].index(p)
    d.annotate(f"{p['plate']} ({int(p['year'])})", (p["dt_d"], p["resid_mag"]), xytext=(-1.6, -0.42 + 0.06 * k),
               textcoords="data", fontsize=7, color=INK2, ha="right",
               arrowprops=dict(arrowstyle="-", color=GRAY, lw=0.6))
d.set_ylim(0.5, -0.5)
d.set_xlabel(f"Days from predicted mid-eclipse, P = {Pc:.3f} d")
d.set_ylabel("Residual (mag, fainter down)")
d.set_title("(d) Plates that exclude P = %.3f–%.3f d" % tuple(iv["P_range"]), loc="left", fontsize=9)
d.legend(loc="lower left", frameon=False, fontsize=7.5)

fig.tight_layout()
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
fig.savefig(OUT, dpi=150)
print(os.path.abspath(OUT))
