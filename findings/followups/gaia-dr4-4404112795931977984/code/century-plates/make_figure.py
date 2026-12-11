"""Century light curve of Gaia DR4 4404112795931977984 (IRAS F15452-0120): DASCH (1907-1983), DSS plates
(1950-1994), ASAS-SN (2014-2026) and ZTF (2018-2025), with a zoom on the 1950 faint episode.

Reads dasch_lightcurve.csv, dasch_summary.json, dss_plates.csv, modern_binned.csv (all next to this
script) and, if present, the DASCH cutouts fetched by dasch_cutouts.py. Writes century_lightcurve.png.

Run: uv run --no-project -q --with numpy,matplotlib,astropy,scipy python make_figure.py
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
C_DASCH, C_DSS, C_ASN, C_ZTF, C_NB, C_EP = "#257de0", "#f47230", "#00b894", "#8e44ad", "#9a9a9a", "#d63031"
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
RA, DEC = 236.9690791, -1.4991597
PM = (-31.66, -23.52)  # mas/yr (Gaia)
NB = (236.959078, -1.496874)  # APASS neighbour 37" away


def rd(name):
    with open(HERE / name) as f:
        return list(csv.DictReader(f))


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=8)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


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


def thumbs(fig, spec, ep):
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import gaussian_filter
    cut = HERE / "dasch_sess" / "cutouts"
    names = ["rb16384", "rb16464", "rb16660", "rb16726"]
    files = [next(iter(sorted(cut.glob(f"*_{n}m*.fits"))), None) if cut.exists() else None for n in names]
    sub = spec.subgridspec(2, 2, wspace=0.05, hspace=0.3)
    info = {p["exposure"].split("_")[0]: p for p in ep}
    for j, (n, fn) in enumerate(zip(names, files)):
        ax = fig.add_subplot(sub[j // 2, j % 2])
        ax.set_xticks([])
        ax.set_yticks([])
        p = info[n]
        lab = (f"{p['dmag_zp']:+.2f} mag" if p.get("dmag_zp") is not None else
               f"not seen (> {p['fainter_than_mag']:.2f} mag fainter)")
        ax.set_title(f"{n.upper()}  {p['date']}\n{lab}", fontsize=7, color=C_EP if p["year"] > 1950 else INK)
        if fn is None:
            ax.text(0.5, 0.5, "run dasch_cutouts.py", ha="center", va="center", fontsize=7, color=INK2)
            continue
        h = fits.open(fn)[0]
        w = WCS(h.header)
        d = gaussian_filter(h.data.astype(float), 1.5)
        yr = p["year"]
        t = SkyCoord(RA + PM[0] * (yr - 2016) / 3.6e6, DEC + PM[1] * (yr - 2016) / 3.6e6, unit="deg")
        x, y = w.world_to_pixel(t)
        xn, yn = w.world_to_pixel(SkyCoord(*NB, unit="deg"))
        r, xi, yi = 45, int(x), int(y)
        im = d[yi - r:yi + r, xi - r:xi + r]
        ax.imshow(im, origin="lower", cmap="gray_r", vmin=np.percentile(im, 10), vmax=np.percentile(im, 99.8))
        ax.plot(r + x - xi, r + y - yi, "o", mfc="none", mec=C_EP, ms=13, mew=1.2)
        ax.plot(r + xn - xi, r + yn - yi, "o", mfc="none", mec=C_DASCH, ms=13, mew=1.2)


def main():
    dl = rd("dasch_lightcurve.csv")
    summ = json.loads((HERE / "dasch_summary.json").read_text())
    dss = rd("dss_plates.csv")
    mod = rd("modern_binned.csv")
    ep = summ["episode_1950"]["plates"]
    tgt = [r for r in dl if r["role"] == "target"]
    ty = np.array([float(r["year"]) for r in tgt])
    td = np.array([float(r["dmag_corrected"]) for r in tgt])

    fig = plt.figure(figsize=(11, 7.6), dpi=110)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], width_ratios=[1.55, 1], hspace=0.62, wspace=0.12)
    ax = fig.add_subplot(gs[0, :])
    style(ax)
    comps = sorted({r["star_row"] for r in dl if r["role"] == "comparison"}, key=int)
    first = True
    for c in comps:
        rows = [r for r in dl if r["star_row"] == c]
        if len(rows) < 20:
            continue
        xs, ms = bin5(rows)
        ax.plot(xs, ms, "-", color="#c8c8c8", lw=1, zorder=1, label="comparison stars, 5-yr medians" if first else None)
        first = False
    ax.scatter(ty, td, s=9, color=C_DASCH, alpha=0.45, lw=0, label=f"DASCH plates after cuts (n = {len(ty)})")
    xs, ms = bin5(tgt)
    ax.plot(xs, ms, "o-", color=C_DASCH, ms=5, mec="white", lw=1.5, label="DASCH 5-yr medians (B$_{\\rm pg}$)")
    epx = [p for p in ep if 1950.2 < p["year"] < 1950.7 and (not p["detected"] or p["dmag_raw"] > 0.5)]
    for p in epx:
        if p["detected"]:
            ax.plot(p["year"], p["dmag_zp"], "o", ms=6, color=C_EP, mec="white", zorder=5)
        else:
            ax.annotate("", (p["year"], p["fainter_than_mag"] + 0.25), (p["year"], p["fainter_than_mag"]),
                        arrowprops=dict(arrowstyle="-|>", color=C_EP, lw=1.3))
            ax.plot(p["year"], p["fainter_than_mag"], "_", ms=9, mew=2, color=C_EP)
    ax.plot([], [], "o", color=C_EP, label="1950 episode (DASCH, any flags; bar + arrow = not seen)")
    for r in dss:
        y = -float(r["dmag"])
        ax.errorbar(float(r["decimalyear"]), y, yerr=float(r["dmag_err"]), fmt="s", ms=6,
                    color=C_DSS, mec="white", mew=1, elinewidth=1.2, capsize=0, zorder=6)
    ax.errorbar([], [], yerr=[], fmt="s", ms=6, color=C_DSS, mec="white", label="DSS plates (POSS-I, SERC, POSS-II)")
    for name, cc, mk in (("ASAS-SN V", C_ASN, "D"), ("ASAS-SN g", C_ASN, "o"), ("ZTF g", C_ZTF, "o"),
                         ("ZTF r", C_ZTF, "D")):
        rr = [r for r in mod if r["survey_band"] == name]
        ax.plot([float(r["year"]) for r in rr], [float(r["dmag"]) for r in rr], mk,
                ms=2.5, color=cc, mec="none", label=f"{name} 30-d medians")
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xlim(1898, 2029)
    ax.set_ylim(2.05, -0.75)
    ax.set_ylabel("Δmag from normal (fainter ↓)", color=INK, fontsize=9)
    ax.set_title("Gaia DR4 4404112795931977984 (IRAS F15452−0120), 1900–2026: Harvard (DASCH) and DSS plates, "
                 "ASAS-SN, ZTF", loc="left", fontsize=10.5, color=INK)
    ax.legend(loc="upper center", ncol=4, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.09))

    # zoom on 1949-1951
    a2 = fig.add_subplot(gs[1, 0])
    style(a2)
    for p in ep:
        x = p["year"]
        if p["detected"]:
            y = p["dmag_zp"] if p["dmag_zp"] is not None else p["dmag_raw"]
            c = C_EP if y > 0.5 else C_DASCH
            a2.plot(x, y, "o", ms=6, color=c, mfc=c if p["passes_adopted_cut"] else "white", mew=1.3)
        else:
            c = C_EP if p["fainter_than_mag"] > 1 else INK2
            a2.annotate("", (x, p["fainter_than_mag"] + 0.3), (x, p["fainter_than_mag"]),
                        arrowprops=dict(arrowstyle="-|>", color=c, lw=1.3))
            a2.plot(x, p["fainter_than_mag"], "_", ms=10, mew=2, color=c)
        if p.get("neighbour_dmag_raw") is not None:
            a2.plot(x, p["neighbour_dmag_raw"], "x", ms=5, color=C_NB)
    for r in dss:
        if float(r["decimalyear"]) < 1960:
            dx = 0.03 if r["band"] == "R" else 0.0
            a2.errorbar(float(r["decimalyear"]) + dx, -float(r["dmag"]), yerr=float(r["dmag_err"]), fmt="s", ms=6,
                        color=C_DSS, mec="white", elinewidth=1.2)
            a2.text(float(r["decimalyear"]) + dx + 0.04, -float(r["dmag"]) + (0.12 if r["band"] == "B" else -0.1),
                    f"POSS-I {r['band']}", fontsize=7, color=C_DSS, va="center")
    a2.plot([], [], "o", color=C_DASCH, label="DASCH target (open = flagged)")
    a2.plot([], [], "_", ms=10, mew=2, color=INK2, label="not seen; bar = plate limit")
    a2.plot([], [], "x", color=C_NB, label='37" neighbour (B = 15.8)')
    a2.plot([], [], "s", color=C_DSS, label="POSS-I O and E, 1950-06-17")
    a2.axhline(0, color=INK2, lw=0.8)
    a2.set_xlim(1949.0, 1951.7)
    a2.set_ylim(2.1, -0.5)
    a2.set_ylabel("Δmag (fainter ↓)", color=INK, fontsize=9)
    a2.set_title("1949–1951: every DASCH plate ≥ 0.5 mag deeper than the star", loc="left", fontsize=9.5, color=INK)
    a2.legend(loc="lower right", fontsize=7, frameon=False, ncol=1)
    thumbs(fig, gs[1, 1], ep)
    fig.text(0.01, 0.0, "Δmag: DASCH relative to the star's median, after an ensemble zero-point from comparison "
             "stars; DSS relative to B/V/R/I predicted from Gaia G and BP−RP; ASAS-SN and ZTF relative to each band's "
             "median.\nThumbnails: Harvard RB plates, 130″ across, north up; red circle = target at the plate epoch, "
             "blue = the 37″ neighbour.", fontsize=7, color=INK2)
    fig.savefig(HERE / "century_lightcurve.png", bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
