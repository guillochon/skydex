#!/usr/bin/env python3
"""Figure: the star on the six DSS plates (cutouts) and its light curve from 1953 to 2025.

Top row: 60 arcsec cutouts of each plate, resampled north up and east left (0.5 arcsec pixels), centred on
the star; ticks mark it. Lower panels: plate magnitudes (calibrated to PS1 g, r or i), the star's PS1 DR2
single-epoch detections (2009-2014) and the ZTF DR24 epochs of the parent finding (2018-2025), one panel per
band. Dashed lines: the ZTF yearly medians of the faintest and brightest years.

Inputs: dss/*.fits, plates.json and ps1_detections.csv (written by plates.py) and the parent finding's
ztf_dr24_lightcurve.csv. Run from the repository root:
    python3 findings/followups/cep-ob3b-yso-j22572702/code/dss-plates/make_figure.py
Needs numpy, matplotlib, astropy, reproject. Writes assets/dss-plates/plates_lightcurve.png.
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.visualization import AsinhStretch, ImageNormalize, ZScaleInterval
from astropy.wcs import WCS
from reproject import reproject_interp

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "assets" / "dss-plates"
PARENT = HERE.parents[3] / "code" / "cep-ob3b-yso-j22572702"
RA, DEC = 344.36258, 62.68539
HALF, PIX = 30.0, 0.5
C_PLATE, C_PS1, C_ZTF, INK2 = "#257de0", "#f47230", "#00b894", "#666666"
ZTF_OID = {"g": 831109300019385, "r": 831209300011348, "i": 831309300016791}

res = json.loads((HERE / "plates.json").read_text())
plates = res["plates"]

fig = plt.figure(figsize=(12, 10))
gs = fig.add_gridspec(4, 6, height_ratios=[1.15, 1, 1, 1], hspace=0.42, wspace=0.12)
n = int(2 * HALF / PIX)
for k, p in enumerate(plates):
    ax = fig.add_subplot(gs[0, k])
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [RA, DEC]
    w.wcs.crpix = [(n + 1) / 2, (n + 1) / 2]
    w.wcs.cdelt = [-PIX / 3600, PIX / 3600]
    h = fits.open(HERE / "dss" / f"{p['dss_survey']}.fits")[0]
    img, _ = reproject_interp((h.data.astype(float), WCS(h.header)), w, shape_out=(n, n))
    lo, _ = ZScaleInterval().get_limits(img[np.isfinite(img)])
    c0 = n // 2
    hi = np.nanmax(img[c0 - 8:c0 + 9, c0 - 8:c0 + 9])
    ax.imshow(img, origin="lower", cmap="gray_r", extent=[HALF, -HALF, -HALF, HALF], interpolation="nearest",
              norm=ImageNormalize(vmin=lo, vmax=hi, stretch=AsinhStretch(0.1)))
    for dx, dy in [(1, 0), (0, 1)]:
        ax.plot([-4 * dx, -10 * dx], [-4 * dy, -10 * dy], color="#ec4647", lw=1.5)
    a = p["ap4"]
    ax.set_title(f"{p['plate']}\n{p['mid_utc'][:10]}", fontsize=8.5, pad=3)
    ax.text(0.04, 0.04, f"{p['ps1_band']} = {a['mag']:.2f} ± {a['err']:.2f}", transform=ax.transAxes, fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax.set_xticks([])
    ax.set_yticks([])

# modern data
det = Table.read(HERE / "ps1_detections.csv", format="csv")
det = det[(det["psfFlux"] > 0) & (det["psfQfPerfect"] > 0.8)]
ps_band = np.array(["grizy"[f - 1] for f in det["filterID"]])
ps_mag = -2.5 * np.log10(np.asarray(det["psfFlux"], float)) + 8.90
ps_yr = Time(np.asarray(det["obsTime"], float), format="mjd").decimalyear
z = Table.read(PARENT / "ztf_dr24_lightcurve.csv", format="csv")
z_yr = Time(np.asarray(z["mjd"], float), format="mjd").decimalyear
states = res["ztf_states"]
labels = {"g": "g (POSS O, Quick V, POSS-II J)", "r": "r (POSS-I E, POSS-II F)", "i": "i (POSS-II N)"}
for row, b in enumerate("gri"):
    ax = fig.add_subplot(gs[row + 1, :])
    sel = np.asarray(z["oid"]) == ZTF_OID[b]
    ax.plot(z_yr[sel], np.asarray(z["mag"], float)[sel], "o", ms=2.5, color=C_ZTF, alpha=0.5, mec="none",
            label="ZTF DR24 epochs (blend of the 0.36\" pair)")
    s = ps_band == b
    ax.plot(ps_yr[s], ps_mag[s], "D", ms=5, color=C_PS1, mec="white", mew=0.6, label="Pan-STARRS1 DR2 epochs")
    for p in plates:
        if p["ps1_band"] != b:
            continue
        a = p["ap4"]
        mk = "s" if p["plate"] == "Quick V" else "o"
        ax.errorbar(p["year"], a["mag"], yerr=a["err"], fmt=mk, ms=8, color=C_PLATE, mec="white", mew=0.8,
                    elinewidth=1.5, capsize=0, zorder=5,
                    label="DSS plate (Quick V: square)" if b == "g" and p["plate"] == "POSS-I O" else
                    ("DSS plate" if p is plates[0] or (b != "g" and p["year"] == min(q["year"] for q in plates if q["ps1_band"] == b)) else None))
        ax.annotate(p["plate"], (p["year"], a["mag"]), xytext=(7, -2), textcoords="offset points", fontsize=8,
                    color="#191919")
    st = states[b]
    for key, txt in (("faintest", "ZTF faintest year"), ("brightest", "ZTF brightest year")):
        ax.axhline(st[key], color=INK2, lw=1, ls="--", zorder=0)
        ax.text(1994.5, st[key], f"{txt} ({st[key + '_year']}): {st[key]:.2f}", fontsize=7.5, color=INK2,
                va="bottom")
    ax.set_xlim(1950, 2027)
    lo = min(np.nanmin(ps_mag[s]), min(p["ap4"]["mag"] - p["ap4"]["err"] for p in plates if p["ps1_band"] == b))
    hi = max(st["faintest"], np.nanpercentile(np.asarray(z["mag"], float)[sel], 99.5))
    ax.set_ylim(hi + 0.4, lo - 0.5)
    ax.set_ylabel(f"{b} (mag)", fontsize=9)
    ax.set_title(labels[b], fontsize=9, loc="left", pad=2)
    ax.grid(color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=8)
    if row == 0:
        ax.legend(fontsize=7.5, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.62, 0.0))
    if row == 2:
        ax.set_xlabel("Year", fontsize=9)
fig.suptitle("2MASS J22572702+6241074 on the DSS plates, 1953-1993 (cutouts 60\" square, N up, E left)",
             fontsize=11, y=0.93)
OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "plates_lightcurve.png", dpi=110, bbox_inches="tight")
print("wrote", OUT / "plates_lightcurve.png")
