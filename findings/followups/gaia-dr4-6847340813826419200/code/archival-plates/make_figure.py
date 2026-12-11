"""Figure: Gaia DR4 6847340813826419200 on the five DSS plates (1954-1994), and its long-term light curve.

Top row: 80 arcsec cutouts of each plate, resampled north up, east left, 0.5 arcsec pixels, centred on the
Gaia position moved to the plate epoch with the DR3 proper motion. Ticks mark the star. Bottom: brightness relative to the pre-event level against year, with a
broken axis. Plates: dmag from dss_photometry.json (relative to PS1 g, r or i). DASCH: detections and
upper limits on the APASS-matched light curve, relative to the DASCH reference magnitude 17.27, shown only
for the 90 plates whose local limit is within 0.5 mag of it (the other 1,852 plates cannot reach the star). Modern: Gaia DR4 G (relative to 16.324), resolved r-band photometry from the parent
finding (relative to PS1 r = 16.286), and ASAS-SN g monthly means from the lightcurve-extension-2026
follow-up (relative to the 2017-18 level).
The committed PNG was then quantised to 256 colours and scaled to 832 px wide to meet the 150 KB image limit.

    uv run --no-project -q --with numpy,matplotlib,astropy,reproject python make_figure.py <dss_dir>
"""

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.visualization import AsinhStretch, ImageNormalize, ZScaleInterval
from astropy.wcs import WCS
from reproject import reproject_interp

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[3] / "code" / "gaia-dr4-6847340813826419200"
ASASSN = HERE.parent / "lightcurve-extension-2026" / "tables" / "target_months_red.csv"
OUT = HERE.parents[1] / "assets" / "archival-plates" / "dss_plates_lightcurve.png"
RA, DEC = 304.728528, -26.146431
PMRA, PMDEC, REF = -4.46, -8.04, 2016.0
HALF, PIX = 40.0, 0.5
COL = {"g": "#1f6fd1", "r": "#d62728", "i": "#7f3fbf"}


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main():
    dss = Path(sys.argv[1])
    res = json.loads((HERE / "dss_photometry.json").read_text())
    plates = res["plates"]
    fig = plt.figure(figsize=(11, 6.6))
    gs = fig.add_gridspec(2, 5, height_ratios=[1, 1.35], hspace=0.22, wspace=0.08)
    n = int(2 * HALF / PIX)
    for j, (name, d) in enumerate(plates.items()):
        ax = fig.add_subplot(gs[0, j])
        dt = d["year"] - REF
        ra = RA + PMRA * dt / 3.6e6 / np.cos(np.radians(DEC))
        de = DEC + PMDEC * dt / 3.6e6
        w = WCS(naxis=2)
        w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        w.wcs.crval = [ra, de]
        w.wcs.crpix = [(n + 1) / 2, (n + 1) / 2]
        w.wcs.cdelt = [-PIX / 3600, PIX / 3600]
        h = fits.open(dss / f"{name}.fits")[0]
        img, _ = reproject_interp((h.data.astype(float), WCS(h.header)), w, shape_out=(n, n))
        lo, _ = ZScaleInterval().get_limits(img[np.isfinite(img)])
        c0 = n // 2
        hi = np.nanmax(img[c0 - 8:c0 + 9, c0 - 8:c0 + 9])
        ax.imshow(img, origin="lower", cmap="gray_r", interpolation="nearest",
                  norm=ImageNormalize(vmin=lo, vmax=hi, stretch=AsinhStretch(0.1)), extent=[HALF, -HALF, -HALF, HALF])
        for dx, dy in [(1, 0), (0, 1)]:
            ax.plot([-4 * dx, -10 * dx], [-4 * dy, -10 * dy], color="#d62728", lw=1.4)
        a = d["aperture_4arcsec"]
        dm = f"{-a['dmag']:+.2f}".replace("-", "\N{MINUS SIGN}")
        ax.set_title(f"{d['series']}\n{d['date_obs'][:10]}", fontsize=8.5, pad=3)
        ax.text(0.04, 0.04, f"{d['ps1_band']} {dm} $\\pm$ {a['dmag_err']:.2f}", transform=ax.transAxes, fontsize=8,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
        ax.set_xlim(HALF, -HALF)
        ax.set_ylim(-HALF, HALF)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.text(0.5, 0.535, "Cutouts 80″ × 80″, N up, E left. Label: plate minus pre-event PS1 magnitude "
             "(positive = fainter).", ha="center", fontsize=8.5)

    # light curve, broken x axis
    ax1 = fig.add_subplot(gs[1, :2])
    ax2 = fig.add_subplot(gs[1, 2:], sharey=ax1)
    for name, d in plates.items():
        a = d["aperture_4arcsec"]
        ax1.errorbar(d["year"], -a["dmag"], a["dmag_err"], fmt="s", ms=7, color=COL[d["ps1_band"]], mec="k",
                     capsize=2, zorder=5)
    dasch = HERE / "dasch_lightcurve_points.csv"
    if dasch.exists():
        for r in rows(dasch):
            y = float(r["year"])
            if float(r["dmag"]) < -0.5 or (r["kind"] == "detection" and float(r["dmag"]) < -0.75):
                continue  # plates that cannot reach the star, and spurious bright detections
            if r["kind"] == "detection":
                ax1.errorbar(y, float(r["dmag"]), float(r["err"]), fmt="o", ms=3, color="0.4", alpha=0.6)
            else:
                ax1.plot(y, float(r["dmag"]), marker="v", ms=3, color="0.7", alpha=0.5, ls="none")
    g = rows(PARENT / "gaia_dr4_epochs.csv")
    ax2.plot([float(r["year"]) for r in g], [float(r["g_mag"]) - 16.324 for r in g], ".", color="k", ms=4,
             label="Gaia DR4 G")
    o = [r for r in rows(PARENT / "resolved_optical.csv") if r["band"] == "r"]
    ax2.errorbar([float(r["year"]) for r in o], [float(r["mag"]) - 16.286 for r in o],
                 [float(r["err"]) for r in o], fmt="D", ms=4, color=COL["r"], mfc="white", label="r (SkyMapper, ZTF, DECam)")
    if ASASSN.exists():
        m = rows(ASASSN)
        fr = np.array([float(r["frac"]) for r in m])
        fe = np.array([float(r["frac_err"]) for r in m])
        yr = np.array([float(r["yr"]) for r in m])
        ok = fr > 2 * fe
        ax2.errorbar(yr[ok], -2.5 * np.log10(fr[ok]), 1.0857 * fe[ok] / fr[ok], fmt="o", ms=3, color=COL["g"],
                     alpha=0.7, label="ASAS-SN g, monthly")
    for ax in (ax1, ax2):
        ax.axhline(0, color="0.6", lw=0.8, ls=":")
        ax.tick_params(labelsize=8.5)
    ax1.set_xlim(1886, 1998)
    ax2.set_xlim(2013.5, 2027)
    ax1.set_ylim(3.8, -0.9)
    ax1.spines["right"].set_visible(False)
    ax2.spines["left"].set_visible(False)
    ax2.tick_params(left=False, labelleft=False)
    ax1.set_ylabel("magnitude relative to pre-event level\n(positive = fainter)", fontsize=9)
    ax1.set_xlabel("year", fontsize=9)
    ax2.set_xlabel("year", fontsize=9)
    hs = [plt.Line2D([], [], marker="s", ls="none", color=COL[b], mec="k", label=f"DSS plate ({b}-like)")
          for b in "gri"]
    if dasch.exists():
        hs.append(plt.Line2D([], [], marker="v", ls="none", color="0.6", label="DASCH limit (B-like)"))
        hs.append(plt.Line2D([], [], marker="o", ls="none", color="0.4", label="DASCH detection"))
    ax1.legend(handles=hs, fontsize=7.5, loc="lower left")
    ax2.legend(fontsize=7.5, loc="lower right")
    fig.suptitle("Gaia DR4 6847340813826419200 (2MASS J20185485−2608470): archival plates and modern light curve",
                 fontsize=10.5, y=0.97)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=150, bbox_inches="tight")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
