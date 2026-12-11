"""Figure for the plate check of Gaia DR4 2010421002384153472: plate cutouts, and plate-era versus modern brightness.

Reads plates.json, the DSS cutouts in dss/ and the parent finding's PS1 DR2, Gaia DR4 and ZTF tables.
Run from this folder:
    uv run --no-project -q --with numpy,matplotlib,astropy python figure.py
"""
import csv
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.time import Time  # noqa: E402
from astropy.wcs import WCS  # noqa: E402

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[3] / "code" / "gaia-dr4-disk-collapse-4153472"
OUT = HERE.parents[1] / "assets" / "poss-plates" / "poss_plates.png"
RA, DEC = 348.636351, 58.532903
NB = (348.6394426900393, 58.53195195975022)
COL = {"g": "#2b6cb0", "r": "#c53030", "i": "#6b46c1"}
HALF = 25.0  # arcsec


def cutout(p):
    """50 arcsec cutout resampled onto an east-left, north-up grid (nearest pixel)."""
    h = fits.open(HERE / "dss" / f"{p['dss']}.fits")[0]
    w = WCS(h.header)
    n = 101
    off = np.linspace(-HALF, HALF, n)
    ex, ny = np.meshgrid(-off, off)  # east offset decreases to the right (east left)
    dec = DEC + ny / 3600
    ra = RA + ex / 3600 / np.cos(np.radians(DEC))
    x, y = w.world_to_pixel_values(ra, dec)
    xi = np.clip(np.round(x).astype(int), 0, h.data.shape[1] - 1)
    yi = np.clip(np.round(y).astype(int), 0, h.data.shape[0] - 1)
    return h.data[yi, xi].astype(float)


def main():
    d = json.loads((HERE / "plates.json").read_text())
    P = d["plates"]
    q = d["target"]["quiescent"]
    fig = plt.figure(figsize=(12, 7.6))
    gs = fig.add_gridspec(2, len(P), height_ratios=[1, 1.6], hspace=0.12, wspace=0.06)
    nbx = (NB[0] - RA) * 3600 * np.cos(np.radians(DEC))
    nby = (NB[1] - DEC) * 3600
    for j, p in enumerate(P):
        ax = fig.add_subplot(gs[0, j])
        s = cutout(p)
        lo, hi = np.percentile(s, [10, 99.7])
        ax.imshow(s, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, extent=[HALF, -HALF, -HALF, HALF])
        ax.plot([7.0, 3.0], [0, 0], c="#c53030", lw=1.6)
        ax.plot([0, 0], [-7.0, -3.0], c="#c53030", lw=1.6)
        ax.plot([nbx, nbx], [nby - 7.0, nby - 3.0], c="#2b6cb0", lw=1.6)
        ax.set_xlim(HALF, -HALF)
        ax.set_ylim(-HALF, HALF)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"{p['series']}  {p['date_obs'][:10]}", fontsize=8.5)
        ax.text(0.04, 0.04, f"{p['ps1_band']} = {p['target_mag']:.2f} ± {p['target_mag_err']:.2f}",
                transform=ax.transAxes, fontsize=7.5, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
    sub = gs[1, :].subgridspec(1, 2, width_ratios=[1.1, 1], wspace=0.04)
    a1 = fig.add_subplot(sub[0])
    a2 = fig.add_subplot(sub[1], sharey=a1)
    # plates
    for p in P:
        b = p["ps1_band"]
        bad = p["target_mag_err"] > 0.5
        a1.errorbar(p["year"], p["target_minus_quiescent"], yerr=p["target_minus_quiescent_err"], fmt="s", ms=7,
                    c=COL[b], mfc="white" if bad else COL[b], mec=COL[b], capsize=3, alpha=0.45 if bad else 1)
        a1.annotate(p["series"].replace("POSS-", ""), (p["year"], p["target_minus_quiescent"]),
                    xytext=(5, -12 if p["series"] == "POSS-II N" else 5), textcoords="offset points", fontsize=7.5)
    a1.set_xlim(1950, 2001)
    a1.set_xlabel("Year (plates)")
    a1.set_ylabel("Magnitude minus post-2018 quiescent level (mag)")
    # modern
    z = list(csv.DictReader(open(PARENT / "ztf_clean_phot.csv")))
    zr = np.array([float(r["mag"]) for r in z if r["flt"] == "zr"])
    zt = Time(np.array([float(r["mjd"]) for r in z if r["flt"] == "zr"]), format="mjd").decimalyear
    a2.plot(zt, zr - np.median(zr[zt > 2018]), ".", ms=1.5, c="0.65", label="ZTF r (minus median)")
    g = list(csv.DictReader(open(PARENT / "gaia_dr4_epoch_phot.csv")))
    gy = Time(np.array([float(r["mjd"]) for r in g]), format="mjd").decimalyear
    a2.plot(gy, np.array([float(r["g_mag"]) for r in g]) - q["gaia_g_quiescent"], "o", ms=3, c="#2f855a",
            label="Gaia DR4 G")
    ps = list(csv.DictReader(open(PARENT / "ps1_dr2_phot.csv")))
    for b in "gri":
        yr = [float(r["year"]) for r in ps if r["band"] == b]
        m = np.array([float(r["mag"]) for r in ps if r["band"] == b]) - q[b]["adopted"]
        a2.errorbar(yr, m, yerr=q[b]["adopted_err"], fmt="o", ms=6, c=COL[b], mfc="white", capsize=2,
                    label=f"PS1 {b}")
    for b in "gri":
        a1.plot([], [], "s", c=COL[b], label=f"plate, PS1 {b} scale")
    a1.plot([], [], "s", c="0.5", mfc="white", alpha=0.5, label="blue plates (error > 0.5 mag)")
    a2.set_xlim(2009.5, 2026)
    a2.set_xlabel("Year (modern surveys)")
    for a in (a1, a2):
        a.axhline(0, c="k", lw=0.8)
        a.grid(alpha=0.25)
    a1.set_ylim(2.0, -0.9)
    plt.setp(a2.get_yticklabels(), visible=False)
    a1.legend(fontsize=7, loc="lower left")
    a2.legend(fontsize=7, loc="lower right", ncol=2)
    a1.set_title("DSS plates 1954-1997", fontsize=9.5)
    a2.set_title("Dipping era 2010-2016 and quiescence after 2017", fontsize=9.5)
    fig.text(0.5, 0.01, "Cutouts 50″ square, north up, east left. Red ticks: target. Blue tick: the 6.74″ "
             "neighbour (Gaia DR4 2010421002384152192). DSS images: STScI, CC BY-NC-SA 4.0. Fainter is down.",
             ha="center", fontsize=8)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=110, bbox_inches="tight")
    print(OUT)


if __name__ == "__main__":
    main()
