"""Figure: Gaia24bux on the six DSS plates, and its plate magnitudes next to the modern levels.

Top: 72 arcsec cutouts of each plate (north up, east left), ticks mark the star.
Bottom: plate magnitudes (g-, r- and i-calibrated) against year, with the modern levels quoted in the
parent finding (PS1 2010-2014 mean, ZTF 2018-2022 median, ZTF 2024-2025 peak).

Inputs: the DSS cache written by dss_plates.py and dss_plates.json.
    uv run --no-project -q --with astropy,numpy,matplotlib,reproject,pillow python make_figure.py --cache DIR --out FILE
"""

import argparse
import io
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.visualization import ZScaleInterval
from astropy.wcs import WCS
from PIL import Image
from reproject import reproject_interp

HERE = Path(__file__).resolve().parent
RA, DEC = 347.4182, 62.4830
HALF, PIX = 36.0, 0.6
COL = {"g": "#1f77b4", "r": "#d62728", "i": "#2ca02c"}
# Modern levels from the parent finding (skydex.org/gaia24bux-early-rise) and PS1 DR2 means
ZTF = {"r": (20.42, 16.49), "g": (21.62, 18.50)}

ap = argparse.ArgumentParser()
ap.add_argument("--cache", default=str(HERE / "dss"))
ap.add_argument("--out", default=str(HERE / "dss_plates.png"))
a = ap.parse_args()
res = json.loads((HERE / "dss_plates.json").read_text())
pl = res["plates"]
ps1 = res["target"]["ps1_mean"]

fig = plt.figure(figsize=(10, 6.0))
gs = fig.add_gridspec(2, 6, height_ratios=[1, 1.9], hspace=0.12, wspace=0.08)
n = int(2 * HALF / PIX)
for j, (name, d) in enumerate(pl.items()):
    ax = fig.add_subplot(gs[0, j])
    out = WCS(naxis=2)
    out.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    out.wcs.crval = [RA, DEC]
    out.wcs.crpix = [(n + 1) / 2, (n + 1) / 2]
    out.wcs.cdelt = [-PIX / 3600, PIX / 3600]
    h = fits.open(Path(a.cache) / f"{name}.fits")[0]
    img, _ = reproject_interp((h.data.astype(float), WCS(h.header)), out, shape_out=(n, n))
    lo, hi = ZScaleInterval(contrast=0.15).get_limits(img[np.isfinite(img)])
    ax.imshow(img, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, extent=[HALF, -HALF, -HALF, HALF])
    for dx, dy in [(1, 0), (0, 1)]:
        ax.plot([-5 * dx, -12 * dx], [-5 * dy, -12 * dy], color="#ff7f0e", lw=1.4)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"{d['series']}\n{d['date']}", fontsize=8.5, pad=3)
    lab = (f"{d['ps1_band']} = {d['target_mag']:.2f}" if d["status"] != "not detected"
           else f"{d['ps1_band']} > {d['limit_50pct_snr3']:.2f}") + f"\nS/N {d['target_snr']:.0f}"
    ax.text(0.04, 0.04, lab, transform=ax.transAxes, fontsize=7.5, va="bottom",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))

ax = fig.add_subplot(gs[1, :])
for name, d in pl.items():
    b, x = d["ps1_band"], d["decimal_year"]
    if d["status"] == "not detected":
        ax.errorbar(x, d["limit_50pct_snr3"], yerr=0.4, uplims=True, color=COL[b], fmt="v", ms=7)
    else:
        mfc = COL[b] if d["status"] == "detected" else "white"
        ax.errorbar(x, d["target_mag"], yerr=d["target_mag_err"], fmt="o", color=COL[b], mfc=mfc, ms=7, capsize=2)
    ax.annotate(d["series"], (x, (d["target_mag"] or d["limit_50pct_snr3"])), xytext=(6, -3),
                textcoords="offset points", fontsize=7.5, color="0.3")
# modern levels
for b in "gri":
    ax.errorbar(2012.0, ps1[b], xerr=2.0, fmt="s", color=COL[b], mfc="white", ms=6, capsize=0)
for b, (q, p) in ZTF.items():
    ax.hlines(q, 2018.0, 2022.6, color=COL[b], lw=2.5)
    ax.hlines(p, 2024.4, 2025.5, color=COL[b], lw=2.5)
ax.text(2012.0, 16.0, "PS1 mean\n2010-14", ha="center", fontsize=7.5, color="0.3")
ax.text(2020.3, 16.0, "ZTF\n2018-22", ha="center", fontsize=7.5, color="0.3")
ax.text(2024.9, 15.6, "ZTF peak\n2024-25", ha="center", fontsize=7.5, color="0.3")
ax.invert_yaxis()
ax.set_xlim(1948, 2029)
ax.set_ylim(22.3, 15.0)
ax.set_xlabel("Year")
ax.set_ylabel("Magnitude (PS1 system)")
for b, lab in [("g", "g (POSS-I O, POSS-II J)"), ("r", "r (POSS-I E, POSS-II F, Quick V)"), ("i", "i (POSS-II N)")]:
    ax.plot([], [], "o", color=COL[b], label=lab)
ax.plot([], [], "o", color="0.4", mfc="white", label="3 ≤ S/N < 5 (marginal)")
ax.plot([], [], "v", color="0.4", label="S/N < 3: 50% plate limit")
ax.legend(fontsize=7.5, loc="lower left", ncol=2, frameon=False)
fig.suptitle("Gaia24bux on the Digitized Sky Survey plates (N up, E left, 72\" boxes)", fontsize=10.5, y=0.93)
buf = io.BytesIO()
fig.savefig(buf, dpi=110, bbox_inches="tight")
im = Image.open(buf).convert("RGB").quantize(colors=128)
im.save(a.out, optimize=True)
print("wrote", a.out, Path(a.out).stat().st_size, "bytes")
