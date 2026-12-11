"""Plate light curves of the four warm-dust stars, one panel per star: DASCH (1889-1983) and DSS (1954-2000).

Reads dasch_lightcurve.csv, dasch_summary.json and dss_plates.csv (next to this script) and writes
plates_lightcurves.png (argument: output path; default next to this script).
Delta m is positive when the star is fainter than normal. DASCH: offset from the star's own median
after the ensemble zero-point. DSS: plate magnitude minus the Gaia DR3 synthetic magnitude in the
plate's band; for J0623+0053 the halo-corrected value on the two plates where the bright
neighbour's halo adds more than 5% of the star's flux (SERC-EJ 1983, POSS-II J 1991), and for J1655-5949 the value minus the median
of its crowding twins (open markers show the uncorrected values).

Run: uv run --no-project -q --with numpy,matplotlib python make_figure.py [out.png]
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
C_DASCH, C_COMP, C_DSS = "#257de0", "#9a9a9a", "#f47230"
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
STARS = ["J0528+7810", "J0623+0053", "J1655-5949", "J2221-0909"]


def rd(name):
    with open(HERE / name) as f:
        return list(csv.DictReader(f))


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "plates_lightcurves.png"
    dl = rd("dasch_lightcurve.csv")
    dss = rd("dss_plates.csv")
    summ = json.loads((HERE / "dasch_summary.json").read_text())
    halo = {(st, p["plate"]): float(np.mean(p["halo_flux_fraction"]))
            for st, v in json.loads((HERE / "dss_plates.json").read_text()).items()
            for p in v["plates"].values() if "halo_flux_fraction" in p}
    fig, axs = plt.subplots(4, 1, figsize=(9, 10.5), dpi=110, sharex=True)
    for ax, star in zip(axs, STARS):
        s = summ[star]
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(INK2)
        ax.tick_params(colors=INK2, labelcolor=INK)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.axhline(0, color=INK2, lw=0.8)
        # comparison stars: 5-yr medians of each, as a grey cloud
        comps = {}
        for r in dl:
            if r["star"] == star and r["role"] == "comparison":
                comps.setdefault(r["star_row"], []).append((float(r["year"]), float(r["dmag_corrected"])))
        first = True
        for pts in comps.values():
            yr, y = np.array(pts).T
            y = y - np.median(y)
            for lo in range(1880, 1995, 5):
                k = (yr >= lo) & (yr < lo + 5)
                if k.sum() >= 5:
                    ax.plot(lo + 2.5, np.median(y[k]), "_", color=C_COMP, ms=9, mew=1.5,
                            label="comparison stars, 5-yr medians" if first else None)
                    first = False
        tg = [(float(r["year"]), float(r["dmag_corrected"])) for r in dl if r["star"] == star and r["role"] == "target"]
        yr, y = np.array(tg).T
        ax.scatter(yr, y, s=9, color=C_DASCH, alpha=0.35, lw=0, label="DASCH single plates")
        b5 = s["bins"]["5yr"]["medians"]
        ax.errorbar([(b["start"] + b["end"]) / 2 for b in b5], [b["median"] for b in b5],
                    yerr=[b["err"] for b in b5], fmt="o", ms=6, color=C_DASCH, mec="white", mew=1,
                    elinewidth=1.3, capsize=0, label="DASCH 5-yr medians")
        first = True
        for r in dss:
            if r["star"] != star:
                continue
            x = float(r["decimalyear"])
            raw = -float(r["dmag"])
            corr = raw
            if halo.get((star, r["plate"]), 0) > 0.05:
                corr = -float(r["dmag_halo_corrected"])
            elif star == "J1655-5949":
                corr = raw + float(r["crowding_twins_median_dmag"])
            if corr != raw:
                ax.plot(x, raw, "s", ms=6, mfc="none", mec=C_DSS, mew=1)
            ax.errorbar(x, corr, yerr=float(r["dmag_err"]), fmt="s", ms=6, color=C_DSS, mec="white", mew=1,
                        elinewidth=1.3, capsize=0, label="DSS plates" if first else None)
            ax.annotate(r["band"], (x, corr), xytext=(5, 4 if r["band"] in "BV" else -10), textcoords="offset points", fontsize=7, color=INK2)
            first = False
        ax.set_ylim(0.75, -0.75)
        ax.set_ylabel("Δm (mag, fainter down)", color=INK, fontsize=9)
        d1, d5 = (s["bins"][w]["fade_depth_flagged_in_90pct_of_bins"] for w in ("1yr", "5yr"))
        lim = []
        if d1 is not None and s["bins"]["1yr"]["n_bins"] >= 3:
            lim.append(f"1-yr fade ≥ {d1:.2f} mag found in 90% of {s['bins']['1yr']['n_bins']} yr")
        if d5 is not None:
            lim.append(f"5-yr fade ≥ {d5:.2f} mag in 90% of {s['bins']['5yr']['n_bins']} bins")
        ax.set_title(f"{star}  (B = {s['gaia_synthetic_B']:.2f}; {len(yr)} DASCH plates, σ = {s['target']['robust_sigma']:.2f} mag)",
                     loc="left", fontsize=10, color=INK)
        ax.text(0.99, 0.04, "; ".join(lim), transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, color=INK2)
    axs[0].legend(loc="upper center", ncol=4, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 1.32))
    axs[-1].set_xlim(1885, 2003)
    axs[-1].set_xlabel("Year", color=INK)
    fig.tight_layout()
    fig.savefig(out)


if __name__ == "__main__":
    main()
