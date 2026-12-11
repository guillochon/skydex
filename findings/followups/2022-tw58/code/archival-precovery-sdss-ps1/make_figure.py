"""Figure: the SDSS and PS1 detections, the residuals of the combined fit, and the sky-plane uncertainty vs time.
-> 2022tw58_precovery.png"""
import bz2, json, math
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import astrom as A

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6})
SDSS_C, PS1_C, MPC_C = "#c2410c", "#1d4ed8", "#6b7280"
new = json.load(open("new_obs.json"))
sd = {m["band"]: m for m in json.load(open("sdss_meas.json")) if "007243" in m["file"]}
stk = {o["date"][:10]: o for o in json.load(open("ps1_stack.json"))}
fit = json.load(open("refit_final.json"))
hold = json.load(open("holdout.json"))

fig = plt.figure(figsize=(9.0, 5.6))
gs = fig.add_gridspec(2, 6, height_ratios=[1, 1.35], hspace=0.12, wspace=0.12)
HW = 7.5  # half-width of stamps (arcsec)


def sdss_stamp(band):
    m = sd[band]
    with fits.open(bz2.open(f"sdss/{m['file']}")) as h:
        img = h[0].data.astype(float); w = WCS(h[0].header)
    g = np.linspace(-HW, HW, 61)
    E, N = np.meshgrid(g, g)
    ra, dec = A.tan_deproj(-E, N, m["ra"], m["dec"])   # east to the left
    x, y = w.all_world2pix(ra, dec, 0)
    s = ndimage.map_coordinates(img, [y, x], order=1)
    return s - np.median(s)


panels = [("SDSS r  2007-12-19", sdss_stamp("r"), SDSS_C, HW), ("SDSS i  2007-12-19", sdss_stamp("i"), SDSS_C, HW)]
for o in new:
    if o["stn"] == "F51":
        d = o["src"].split()[1]
        s = np.load(f"ps1cache/stack_{stk[d]['night_mjd']}.npy")
        # PS1 warps: north up, east toward -x (CD1_1 < 0), so drawn as-is with x increasing to the right = west
        s = ndimage.zoom(s, 0.25 / (2 * HW / 60), order=1)   # to the SDSS stamp sampling
        panels.append((f"PS1 {stk[d]['bands']}  {d}", s, PS1_C, s.shape[0] * (2 * HW / 60) / 2))
for j, (t, s, col, hw) in enumerate(panels):
    ax = fig.add_subplot(gs[0, j])
    nz = 1.4826 * np.median(np.abs(s - np.median(s)))
    ax.imshow(s, origin="lower", cmap="gray_r", vmin=-2.5 * nz, vmax=6 * nz, extent=[hw, -hw, -hw, hw])
    ax.set_xlim(HW, -HW); ax.set_ylim(-HW, HW)
    for a, b in (((1.2, 2.6), (0, 0)), ((0, 0), (1.2, 2.6))):
        ax.plot(a, b, color=col, lw=1.2); ax.plot([-v for v in a], [-v for v in b], color=col, lw=1.2)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(t, fontsize=7, color=col)
    if j == 0:
        ax.text(HW - 0.5, -HW + 0.5, "N up, E left\nSDSS 15\" wide\nPS1 12.5\" wide", fontsize=6, va="bottom")

ax = fig.add_subplot(gs[1, :3])
for r in fit["combined"]["resid"]:
    t = float(r["utc"][:4]) + (int(r["utc"][5:7]) - 0.5) / 12
    col = SDSS_C if r["src"].startswith("SDSS") else PS1_C if r["src"].startswith("PS1") else MPC_C
    ax.errorbar(t - 0.08, r["dE"], yerr=r["sE"], fmt="o", ms=3, color=col, lw=0.7)
    ax.errorbar(t + 0.08, r["dN"], yerr=r["sN"], fmt="s", ms=3, color=col, mfc="white", lw=0.7)
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("year"); ax.set_ylabel("residual (arcsec)"); ax.set_xticks(range(2008, 2027, 3))
ax.set_ylim(-0.45, 0.45)
el = fit["combined"]["elements"]["bary"]
ax.set_title(f"Combined fit, {fit['combined']['n_obs']} positions: chi2 {fit['combined']['chi2']:.1f} / {fit['combined']['dof']} dof", fontsize=8)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color=SDSS_C, marker="o", ls="", label="SDSS (this work)"),
                   Line2D([], [], color=PS1_C, marker="o", ls="", label="PS1 stacks (this work)"),
                   Line2D([], [], color=MPC_C, marker="o", ls="", label="MPC: DECam, Rubin"),
                   Line2D([], [], color="k", marker="o", ls="", label="RA cos Dec"),
                   Line2D([], [], color="k", marker="s", mfc="white", ls="", label="Dec")],
          fontsize=6, ncol=2, loc="lower left", frameon=False)

ax = fig.add_subplot(gs[1, 3:])
sv = hold["sigma_vs_year"]
ax.semilogy(sv["year"], sv["mpc_only"], color=MPC_C, label="MPC-held data only (2022-2026)")
ax.semilogy(sv["year"], sv["combined"], color="k", label="with SDSS + PS1 (2007-2026)")
for o in new:
    t = float(o["utc"][:4]) + (int(o["utc"][5:7]) - 0.5) / 12
    ax.axvline(t, color=SDSS_C if o["stn"] == "645" else PS1_C, lw=0.6, alpha=0.6)
ax.set_xlabel("year"); ax.set_ylabel("1-sigma sky position error (arcsec)")
ax.yaxis.set_label_position("right"); ax.yaxis.tick_right()
mo = fit["mpc_only"]["elements"]["bary"]
ax.set_title(f"barycentric a: {mo['a']['value']:.2f} ± {mo['a']['sigma']:.2f} -> {el['a']['value']:.3f} ± {el['a']['sigma']:.3f} au", fontsize=8)
ax.legend(fontsize=6, frameon=False, loc="upper right")
fig.suptitle("2022 TW58: archival SDSS (2007) and Pan-STARRS1 (2011-2014) detections", fontsize=9, y=0.98)
plt.savefig("2022tw58_precovery.png", dpi=130, bbox_inches="tight")
