"""Four-panel figure for the PSDN01 precovery follow-up, from the scripts' output files only.

    python make_figure.py FLUXTEST.json PS1_NULL_DIR DYN.npz FITS_JSON(comma list: label=path) OUT.png
"""
import json, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

BLUE, ORANGE, GREY, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
ft = json.load(open(sys.argv[1]))
ps1 = json.load(open(Path(sys.argv[2]) / "ps1_null.json"))
pmap = np.load(Path(sys.argv[2]) / "ps1_null_map.npz")
dyn = np.load(sys.argv[3])
fits = [x.split("=", 1) for x in sys.argv[4].split(",")]

fig, ax = plt.subplots(2, 2, figsize=(10, 7.6))
# (a) DECam forced flux ratio
a = ax[0, 0]
from datetime import datetime
for flag, col, lab, mk in (("known", BLUE, "12 skydex detections", "o"), ("clean", ORANGE, "6 new exposures, clean", "s"),
                           ("star_within_6", GREY, "new, star 3-6\" away", "^"), ("static_blend", GREY, "new, static blend", "x")):
    sel = [r for r in ft["rows"] if r["flag"] == flag]
    if not sel:
        continue
    t = [datetime.fromisoformat(r["utc"]) for r in sel]
    a.errorbar(t, [r["ratio"] for r in sel], [r["ratio_err"] for r in sel], fmt=mk, color=col, ms=6, lw=1.2,
               capsize=0, label=lab, mfc=col if mk != "x" else None)
g = ft["groups"]
a.axhline(1, color=INK2, lw=1, ls="--")
a.axhline(0, color=INK2, lw=0.8)
a.axhspan(g["new, clean"]["ratio"] - g["new, clean"]["err"], g["new, clean"]["ratio"] + g["new, clean"]["err"], color=ORANGE, alpha=0.15, lw=0)
a.set_ylabel("forced flux / flux predicted from skydex H")
a.set_title(f"(a) DECam forced photometry at the W84-orbit position\nnew clean exposures: {g['new, clean']['ratio']:.2f} ± {g['new, clean']['err']:.2f} "
            f"({g['new, clean']['z_from_0']:.1f}σ above zero)", fontsize=9, loc="left", color=INK)
a.legend(fontsize=7.5, frameon=False, loc="upper left")
a.set_ylim(-0.6, 3.0)
# (b) PS1 calibrated S/N map
b = ax[0, 1]
gr, S = pmap["grid"], pmap["S"]
m = np.abs(gr) <= 10
cmap = LinearSegmentedColormap.from_list("div", ["#1757ac", "#efefef", "#f47230"])
im = b.imshow(S[np.ix_(m, m)], origin="lower", extent=[gr[m][0], gr[m][-1], gr[m][0], gr[m][-1]], cmap=cmap, vmin=-4, vmax=4)
b.invert_xaxis()
r0 = ps1["results"][0]
b.add_patch(plt.Circle((0, 0), 3, fill=False, color=INK, lw=1))
b.plot([0], [0], "+", color=INK, ms=10)
b.plot([r0["peak3"]["dx"]], [r0["peak3"]["dy"]], "o", mfc="none", color=INK, ms=8)
b.set_xlabel("offset east (arcsec)"); b.set_ylabel("offset north (arcsec)")
fig.colorbar(im, ax=b, label="stack S/N (empirical noise)", shrink=0.85)
b.set_title(f"(b) PS1 2009-14, {r0['n_warps']} warps on the W84-only orbit\n"
            f"S/N at orbit {r0['snr_nominal']:+.2f} (exp. {r0['expected_snr']:.2f}); peak <3\" {r0['peak3']['snr']:.2f}, FAP {r0['fap_peak3']:.2f}",
            fontsize=9, loc="left", color=INK)
# (c) dynamics
c = ax[1, 0]
t = dyn["t_yr"] / 1e6
for k in range(1, dyn["a"].shape[1]):
    c.plot(t, dyn["a"][:, k], color=GREY, lw=0.4, alpha=0.5)
c.plot(t, dyn["a"][:, 0], color=BLUE, lw=1.5, label="nominal")
c.set_xlabel("time from 2023 (Myr)"); c.set_ylabel("barycentric a (au)")
c2 = c.inset_axes([0.58, 0.68, 0.4, 0.3])
c2.plot(t, dyn["q"][:, 0], color=BLUE, lw=0.8)
c2.fill_between(t, dyn["q"].min(1), dyn["q"].max(1), color=GREY, alpha=0.3, lw=0)
c2.set_ylabel("q (au)", fontsize=7); c2.tick_params(labelsize=6)
dj = json.load(open(Path(sys.argv[3]).with_suffix(".json")))
c.set_title(f"(c) {dj['n']} orbits, Sun + giant planets, {dj['t_myr']:.0f} Myr: all scatter in a\n"
            f"median max |Δa|/a in 10 Myr {100 * dj['median_max_da_10myr']:.0f}%; q stays {dj['q_min']:.2f}-{dj['q_max']:.2f} au",
            fontsize=9, loc="left", color=INK)
# (d) a with errors
d = ax[1, 1]
labels, vals, errs, cols = [], [], [], []
for lab, path in fits:
    if path.endswith(".json"):
        f = json.load(open(path))
        sc = max(1.0, f["chi2"] / f["dof"]) ** 0.5
        labels.append(lab); vals.append(f["bary"]["a"][0]); errs.append(f["bary"]["a"][1] * sc); cols.append(BLUE)
    else:
        v, e = map(float, path.split("+-"))
        labels.append(lab); vals.append(v); errs.append(e); cols.append(GREY)
y = np.arange(len(labels))[::-1]
for yy, v, e, col in zip(y, vals, errs, cols):
    d.errorbar([v], [yy], xerr=[e], fmt="o", color=col, ms=7, lw=2, capsize=0)
    d.text(v, yy + 0.22, f"{v:.2f} ± {e:.2f}", ha="center", fontsize=8, color=INK)
d.set_yticks(y); d.set_yticklabels(labels, fontsize=8)
d.set_xlabel("barycentric a (au), 1σ scaled by √(χ²/dof)")
d.set_ylim(-0.6, len(labels) - 0.3)
d.set_title("(d) Semimajor axis: skydex (grey), this refit (blue)", fontsize=9, loc="left", color=INK)
fig.tight_layout()
fig.savefig(sys.argv[5], dpi=110)
print("wrote", sys.argv[5])
