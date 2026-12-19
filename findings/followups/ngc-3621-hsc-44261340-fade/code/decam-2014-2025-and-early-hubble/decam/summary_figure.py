"""Summary figure for the DECam 2014-2025 follow-up: present/2003 flux ratio per frame and per season (after the
local-offset correction), plus data / 2003 scene model / residual stamps for two epochs.
Reads decam_results.json and stamps/*.npz (written by scene_fit.py); writes decam.webp."""
import json, os, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
dy = lambda mjd: 2000.0 + (np.asarray(mjd, float) - 51544.5)/365.25  # MJD -> decimal year
from PIL import Image
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "decam_results.json")))
fr = [r for r in R["frames_local_corrected"] if r["filter"] in ("DECam_i", "DECam_z", "DECam_Y")]
STAMPS = [("2017-04-07 z, 123 s", "c4d_170407_001430_ooi_z_ls9_N15.npz"), ("2025-02-20 z, 60 s", "c4d_250220_054305_ooi_z_v1_N4.npz")]

fig = plt.figure(figsize=(9, 6.4), dpi=110)
ax = fig.add_axes([0.08, 0.47, 0.9, 0.48])
for band, mk, col in (("DECam_i", "o", "#c0504d"), ("DECam_z", "s", "#4f6fa8")):
    s = [r for r in fr if r["filter"] == band]
    t = dy([r["mjd"] for r in s])
    ax.errorbar(t, [r["ratio"] for r in s], [r["err"] for r in s], fmt=mk, ms=4, color=col, alpha=0.55, lw=0.8, label=band[-1] + " frames")
for yr, m in R["by_season_local_corrected"].items():
    sel = [r["mjd"] for r in fr if r["date"][:4] == yr]
    ax.errorbar(dy(np.mean(sel)) + 0.12, m["mean"], m["err_scaled"], fmt="D", ms=7, color="k", mfc="w", mew=1.5, lw=1.5, capsize=3,
                label="season mean" if yr == "2014" else None)
a = R["all_izY_local_corrected"]
ax.axhline(1, color="#2e8b57", ls="--", lw=1.2); ax.text(2013.6, 1.05, "2003 Hubble brightness", color="#2e8b57", fontsize=9)
ax.axhline(0, color="0.4", lw=0.8); ax.text(2013.6, 0.05, "star gone", color="0.4", fontsize=9)
ax.axhspan(a["mean"] - a["err"], a["mean"] + a["err"], color="0.85", zorder=0)
ax.text(2023.4, 0.45, "all 18 frames: %+.2f ± %.2f\n3σ upper limit %.2f" % (a["mean"], a["err"], a["mean"] + 3*a["err"]), ha="center", fontsize=9)
ax.set_xlim(2013.5, 2026); ax.set_ylim(-2.3, 1.6)
ax.set_ylabel("flux at star / 2003 flux"); ax.set_xlabel("year")
ax.legend(loc="lower right", fontsize=8, ncol=4, frameon=False)
ax.set_title("DECam i/z forced photometry at HSC 44261340, 2014–2025", fontsize=11)

for k, (lab, f) in enumerate(STAMPS):
    d = np.load(os.path.join(HERE, "stamps", f)); tx, ty = float(d["tx"]), float(d["ty"]); h = 20
    cx, cy = int(round(tx)), int(round(ty))
    cut = lambda im: im[cy-h:cy+h+1, cx-h:cx+h+1]
    D, M = cut(d["data"]), cut(d["model"])
    v = np.nanpercentile(M, [2, 99.5]); rs = np.nanstd(cut(d["data"] - d["model"]))
    for j, (im, nm, lim, cm) in enumerate(((D, "data", v, "gray_r"), (M, "2003 scene model", v, "gray_r"), (D - M, "data − model", (-4*rs, 4*rs), "RdBu_r"))):
        a2 = fig.add_axes([0.04 + k*0.49 + j*0.155, 0.04, 0.145, 0.3])
        a2.imshow(im, origin="lower", cmap=cm, vmin=lim[0], vmax=lim[1], interpolation="nearest")
        a2.add_patch(plt.Circle((h + tx - cx, h + ty - cy), 3.8, fill=False, color="#e08000", lw=1.3))
        a2.set_xticks([]); a2.set_yticks([]); a2.set_title(nm, fontsize=8)
    fig.text(0.04 + k*0.49 + 0.23, 0.37, lab, ha="center", fontsize=9)
fig.text(0.5, 0.005, "Stamps are 10.5″ across; the orange circle (1″ radius) marks the star. A dark hole in the residual means the star is fainter than in 2003.",
         ha="center", fontsize=7.5)
png = os.path.join(HERE, "decam.png"); fig.savefig(png); plt.close(fig)
Image.open(png).convert("RGB").save(os.path.join(HERE, "decam.webp"), quality=82, method=6); os.remove(png)
print(os.path.getsize(os.path.join(HERE, "decam.webp")), "bytes")
