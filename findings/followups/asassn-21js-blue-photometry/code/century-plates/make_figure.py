"""Century light curve of ASASSN-21js: DASCH (1890-1955), DSS UK Schmidt plates (1979-1997), ASAS-SN (2016-2026).

Reads dasch_lightcurve.csv, dasch_summary.json, dss_plates.csv, asassn_binned.csv, asassn_summary.json
(all next to this script) and writes century_lightcurve.png.

Run: uv run --no-project -q --with numpy,matplotlib python make_figure.py
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
C_DASCH, C_DSS, C_G, C_V = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"


def rd(name):
    with open(HERE / name) as f:
        return list(csv.DictReader(f))


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def main():
    dl = rd("dasch_lightcurve.csv")
    summ = json.loads((HERE / "dasch_summary.json").read_text())
    dss = rd("dss_plates.csv")
    asn = rd("asassn_binned.csv")
    asum = json.loads((HERE / "asassn_summary.json").read_text())
    tgt = [r for r in dl if r["role"] == "target"]
    ty = np.array([float(r["year"]) for r in tgt])
    td = np.array([float(r["dmag_corrected"]) for r in tgt])
    b1 = summ["target_bins"]["1yr"]
    depth = asum["g_deepest_halfyear"]["dmag"]

    fig = plt.figure(figsize=(11, 7.2), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[1.6, 1], hspace=0.38, wspace=0.22)
    ax = fig.add_subplot(gs[0, :])
    style(ax)
    ax.scatter(ty, td, s=7, color=C_DASCH, alpha=0.25, lw=0, label=f"DASCH single plates (n = {len(ty)})")
    ax.errorbar([(b["start"] + b["end"]) / 2 for b in b1], [b["median"] for b in b1], yerr=[b["err"] for b in b1],
                fmt="o", ms=5, color=C_DASCH, mec="white", mew=1, elinewidth=1.2, capsize=0,
                label="DASCH 1-yr medians (B$_{\\rm pg}$)")
    for r in dss:
        ax.errorbar(float(r["decimalyear"]), float(r["dmag"]) * -1, yerr=float(r["dmag_err"]), fmt="s", ms=7,
                    color=C_DSS, mec="white", mew=1, elinewidth=1.2, capsize=0)
        ax.text(float(r["decimalyear"]), -0.32, f'{r["series"]} ({r["band"]})', rotation=90, ha="center",
                va="bottom", fontsize=7, color=INK2)
    ax.errorbar([], [], yerr=[], fmt="s", ms=7, color=C_DSS, mec="white", label="DSS plates (UK Schmidt, AAO)")
    for band, c in (("V", C_V), ("g", C_G)):
        rr = [r for r in asn if r["band"] == band]
        ax.plot([float(r["year"]) for r in rr], [float(r["dmag"]) for r in rr], "o", ms=3.5, color=c, mec="none",
                label=f"ASAS-SN {band} 30-d medians")
    ax.axhline(0, color=INK2, lw=0.8)
    ax.axhline(depth, color=INK2, lw=0.8, ls="--")
    ax.text(1886, depth + 0.03, f"depth of the 2021 dimming ({depth:.2f} mag, ASAS-SN g half-year median)",
            fontsize=8, color=INK2, va="top")
    ax.axvspan(1955, 1978, color="#f3f3f3", zorder=0)
    ax.text(1966.5, -0.62, "no usable\nplates", fontsize=7.5, color=INK2, ha="center")
    ax.set_xlim(1884, 2028)
    ax.set_ylim(0.85, -0.75)
    ax.set_ylabel("Δmag from normal (fainter ↓)", color=INK)
    ax.set_title("ASASSN-21js, 1890–2026: Harvard (DASCH) and DSS plates with ASAS-SN", loc="left",
                 fontsize=11, color=INK)
    ax.legend(loc="lower left", ncol=3, fontsize=7.5, frameon=False, bbox_to_anchor=(0.0, -0.02))

    # control: 5-yr medians of target and comparison stars
    ax2 = fig.add_subplot(gs[1, 0])
    style(ax2)
    comps = sorted({r["star_row"] for r in dl if r["role"] == "comparison"}, key=int)

    def bin5(rows):
        y = np.array([float(r["year"]) for r in rows])
        d = np.array([float(r["dmag_corrected"]) for r in rows])
        d = d - np.median(d)
        xs, ms = [], []
        for lo in range(1885, 1995, 5):
            s = (y >= lo) & (y < lo + 5)
            if s.sum() >= 5:
                xs.append(lo + 2.5)
                ms.append(np.median(d[s]))
        return xs, ms

    for i, c in enumerate(comps):
        xs, ms = bin5([r for r in dl if r["star_row"] == c])
        ax2.plot(xs, ms, "-", color="#b9b9b9", lw=1, label=f"{len(comps)} comparison stars" if i == 0 else None)
    xs, ms = bin5(tgt)
    ax2.plot(xs, ms, "o-", color=C_DASCH, lw=2, ms=4, label="ASASSN-21js")
    ax2.axhline(depth, color=INK2, lw=0.8, ls="--")
    ax2.set_xlim(1885, 1960)
    ax2.set_ylim(0.45, -0.35)
    ax2.set_ylabel("5-yr median Δmag (fainter ↓)", color=INK)
    ax2.set_title("Control: DASCH 5-yr medians vs comparison stars", loc="left", fontsize=9.5, color=INK)
    ax2.legend(loc="lower right", fontsize=7.5, frameon=False)
    for b in summ["event_search_5yr"]["target_flagged"]:
        n = next(x["n"] for x in summ["target_bins"]["5yr"] if x["start"] == b["year"])
        ax2.annotate(f'{b["dmag"]:.2f} ± {b["err"]:.2f}\n(n = {n})', (b["year"] + 2.5, b["dmag"]), xytext=(10, 10),
                     textcoords="offset points", fontsize=7, color=INK,
                     bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))

    ax3 = fig.add_subplot(gs[1, 1])
    style(ax3)
    for band, c in (("V", C_V), ("g", C_G)):
        rr = [r for r in asn if r["band"] == band]
        ax3.errorbar([float(r["year"]) for r in rr], [float(r["dmag"]) for r in rr],
                     yerr=[float(r["dmag_err"]) for r in rr], fmt="o", ms=3, color=c, elinewidth=0.8,
                     label=f"ASAS-SN {band}")
    ax3.axhline(0, color=INK2, lw=0.8)
    ax3.axhline(depth, color=INK2, lw=0.8, ls="--")
    ax3.set_xlim(2015.8, 2027.2)
    ax3.set_ylim(0.32, -0.08)
    ax3.set_title("The 2021 dimming (ASAS-SN Sky Patrol V3)", loc="left", fontsize=9.5, color=INK)
    ax3.legend(loc="lower left", fontsize=7.5, frameon=False)
    fig.text(0.01, 0.005, "Δmag: DASCH relative to the star's 1890–1955 median after an ensemble zero-point from "
             "comparison stars; DSS relative to Gaia DR3 synthetic B/V/R/I; ASAS-SN relative to the pre-2020.8 median.",
             fontsize=7, color=INK2)
    fig.savefig(HERE / "century_lightcurve.png", bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
