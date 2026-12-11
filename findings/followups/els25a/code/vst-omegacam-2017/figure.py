"""Figure: ELS25A in KiDS VST/OmegaCAM 2017 exposures, the blind scan, the refit residuals and phi*.
python figure.py OUT.png"""
import json, math, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
from pathlib import Path
R = json.load(open("vst_r_summary.json"))
G = json.load(open("vst_g.json"))
if not Path("stamps.npz").exists():       # +-8" crops of the residual stacks written by vst_phot.py (0.2" grid)
    Sr, Sg = np.load("vst_r_stacks.npz"), np.load("vst_g_stacks.npz")
    c = lambda im: im[150 - 40:150 + 41, 150 - 40:150 + 41].astype(np.float32)
    np.savez_compressed("stamps.npz", r_obj=c(Sr["obj"]), r_sky=c(Sr["sky"]), g_obj=c(Sg["obj"]), grid=0.2)
ST = np.load("stamps.npz")
F = json.load(open("fit_new.json"))
L = json.load(open("libration.json"))

fig = plt.figure(figsize=(12, 7.2))
gs = fig.add_gridspec(2, 4, height_ratios=[1, 1], hspace=0.38, wspace=0.32)
H = 8.0   # arcsec half-size shown


def stamp(ax, img, grid, title):
    n = img.shape[0] // 2
    k = int(H / grid)
    cut = img[n - k:n + k + 1, n - k:n + k + 1]
    s = 1.4826 * np.nanmedian(np.abs(cut - np.nanmedian(cut)))
    ax.imshow(cut, origin="lower", cmap="gray_r", vmin=-2.5 * s, vmax=5 * s, extent=[H, -H, -H, H])
    ax.plot([0], [0], marker="+", ms=26, mew=0.8, color="tab:red", alpha=0.5)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel('East offset (")', fontsize=8)
    ax.set_ylabel('North offset (")', fontsize=8)
    ax.tick_params(labelsize=7)


cr, cg = R["combined"]["fixed"], G["combined"]["fixed"]
stamp(fig.add_subplot(gs[0, 0]), ST["r_obj"], float(ST["grid"]),
      f"VST r, 2017-11-17, {len(R['exposures'])} x 360 s\nstacked on predicted motion: S/N {cr['snr']:.1f}")
stamp(fig.add_subplot(gs[0, 1]), ST["r_sky"], float(ST["grid"]),
      "same exposures, stacked on the sky\n(a mover smears along its 2.4\" path)")
stamp(fig.add_subplot(gs[0, 2]), ST["g_obj"], float(ST["grid"]),
      f"VST g, 2017-11-14, {len(G['exposures'])} x 180 s\nstacked on predicted motion: S/N {cg['snr']:.1f}")

# blind scan
ax = fig.add_subplot(gs[0, 3])
cs = R["blind_scan"]["clean_summary"]
pr = np.loadtxt("vst_r_blind_profile.csv", delimiter=",", skiprows=1)
ax.plot(pr[:, 0], pr[:, 1], lw=0.6, color="0.3")
ax.axvline(0, color="tab:red", lw=0.6, alpha=0.6)
x = np.linspace(-90, 90, 400)
ax2 = ax.twinx()
ax2.fill_between(x, np.exp(-0.5 * ((x - cs["clone_along_mean"]) / cs["sigma_major_2025only"]) ** 2), color="tab:blue", alpha=0.15, lw=0)
ax2.set_ylim(0, 1.05)
ax2.set_yticks([])
ax.set_ylim(-1, 10)
ax.set_xlim(-90, 90)
ax.set_xlabel('offset along the 2025-26-only\norbit\'s uncertainty axis (")', fontsize=8)
ax.set_ylabel("stacked S/N (highest across track)", fontsize=8)
ax.set_title('blind search, VST r, +-90" x +-2"\nshaded: 2025-26-only prediction', fontsize=9)
ax.tick_params(labelsize=7)

# residuals of the refit
ax = fig.add_subplot(gs[1, 0:2])
col = {"W84": "tab:gray", "X05": "tab:blue", "309": "tab:red"}
lab = {"W84": "DECam (W84)", "X05": "Rubin (X05)", "309": "VST, this work (309)"}
seen = set()
for r in F["residuals"]:
    y = int(r["t"][:4]) + (int(r["t"][5:7]) - 0.5) / 12
    for v, mk in ((r["dE"], "o"), (r["dN"], "^")):
        ax.plot(y, v, mk, ms=4 if r["stn"] != "309" else 7, color=col[r["stn"]], alpha=0.8,
                label=lab[r["stn"]] if (r["stn"], mk) not in seen and mk == "o" else None)
    seen.add((r["stn"], "o"))
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("year", fontsize=8)
ax.set_ylabel('residual (") (o RA cos dec, ^ Dec)', fontsize=8)
ax.set_title(f"N-body refit with the VST points: {F['n_obs']} positions, rms {F['rms_1d']:.3f}\"", fontsize=9)
ax.legend(fontsize=7, loc="lower left")
ax.tick_params(labelsize=7)

# phi*
ax = fig.add_subplot(gs[1, 2:4])
S = L["series"]
t = np.array(S["t_kyr"])
for j in range(len(S["phi_deg"]) - 1, -1, -1):
    p = np.array([np.nan if v is None else v for v in S["phi_deg"][j]])
    ax.plot(t, p, ".", ms=1.2 if j == 0 else 0.6, color="k" if j == 0 else "tab:blue", alpha=1 if j == 0 else 0.3)
ax.axvline(0, color="tab:red", lw=0.6)
ax.set_xlim(t.min(), t.max())
ax.set_ylim(0, 360)
ax.set_yticks([0, 90, 180, 270, 360])
ax.set_xlabel("time from 2024 Dec (kyr)", fontsize=8)
ax.set_ylabel("phi* = M - lambda_N + Omega - omega (deg)", fontsize=8)
ax.set_title(f"1:-1 angle, IAS15: nominal (black) and 20 of {L['n_clones'] - 1} clones (blue)", fontsize=9)
ax.tick_params(labelsize=7)
fig.savefig(out, dpi=110, bbox_inches="tight")
