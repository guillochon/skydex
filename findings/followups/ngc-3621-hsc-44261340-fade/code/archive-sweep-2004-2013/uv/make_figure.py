"""Figure + combined results JSON: GALEX coadd cutouts, GALEX visit light curve,
Swift/UVOT pre (2011-12) vs reference (2017-24) cutouts and per-epoch differences."""
import os, json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy.time import Time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

HERE = os.path.dirname(os.path.abspath(__file__))
T = SkyCoord(169.553735, -32.828286, unit="deg")
g = json.load(open(os.path.join(HERE, "results_photometry.json")))
uv = json.load(open(os.path.join(HERE, "swift_uvot", "uvot_results.json")))
z0 = json.load(open(os.path.join(HERE, "z0mgs", "z0mgs_results.json")))

fig = plt.figure(figsize=(15, 10))
gs = fig.add_gridspec(2, 4, height_ratios=[1, 1])
half = 40  # 60" half-width in 1.5" pixels
for i, (band, b) in enumerate([("FUV", "fd"), ("NUV", "nd")]):
    h = fits.open(os.path.join(HERE, "data", f"NGA_NGC3621-{b}-int.fits.gz"))[0]
    sk = fits.getdata(os.path.join(HERE, "data", f"NGA_NGC3621-{b}-skybg.fits.gz"))
    w = WCS(h.header); x, y = [float(v) for v in w.world_to_pixel(T)]
    xi, yi = int(round(x)), int(round(y))
    cut = (h.data - sk)[yi - half:yi + half + 1, xi - half:xi + half + 1]
    ax = fig.add_subplot(gs[0, i])
    v = np.nanpercentile(cut, [5, 99.5])
    ax.imshow(np.arcsinh(cut / (0.2 * v[1])), origin="lower", cmap="magma",
              extent=[half * 1.5, -half * 1.5, -half * 1.5, half * 1.5])
    ax.add_patch(Circle((-(x - xi) * 1.5, (y - yi) * 1.5), 6, fill=False, color="cyan", lw=1.2))
    for r in (9, 15): ax.add_patch(Circle((-(x - xi) * 1.5, (y - yi) * 1.5), r, fill=False, color="cyan", lw=0.6, ls="--"))
    c = g["coadd"][band]
    ax.set_title(f"GALEX {band} NGA coadd 2005-02..2008-01 ({c['exptime_at_position_s']:.0f} s)\n"
                 f"r=6\": {c['ap6_mag_AB_raw']:.2f} AB; pt-src 3σ excess < {c['point_source_3sigma_limit_mag_AB']:.2f} "
                 f"(M>{c['point_source_3sigma_limit_abs_mag']:.1f})", fontsize=8)
    ax.set_xlabel('ΔRA ["] (E left)'); ax.set_ylabel('ΔDec ["]')
# UVOT cutouts: UVW2 pre vs ref
for j, f in enumerate(["uw2", "um2"]):
    p = os.path.join(HERE, "swift_uvot", f"cut_{f}_pre.npy"); r_ = os.path.join(HERE, "swift_uvot", f"cut_{f}_ref.npy")
    if not (os.path.exists(p) and os.path.exists(r_)): continue
    pre, ref = np.load(p), np.load(r_)
    if pre.size < 10: continue
    n = pre.shape[0]; c0 = n // 2; hw = 60
    ax = fig.add_subplot(gs[0, 2 + j])
    nm = {"uw2": "UVW2", "um2": "UVM2"}[f]
    fu = uv["filters"].get(nm, {})
    st = fu.get("stacks", {})
    a = st.get("2011-2012_stack", {}) or {}
    slope = a.get("fit_slope", 1.0); off = a.get("fit_offset", 0.0)
    # difference image in reference units, after per-aperture linear fit (offset per 3" aperture -> per pixel)
    npx = np.pi * 3.0 ** 2
    diff = (pre - off / npx) / slope - ref
    sub = diff[c0 - hw:c0 + hw + 1, c0 - hw:c0 + hw + 1]
    s = np.nanstd(sub)
    ax.imshow(sub, origin="lower", cmap="RdBu_r", vmin=-4 * s, vmax=4 * s, extent=[hw, -hw, -hw, hw])
    ax.add_patch(Circle((0, 0), 3, fill=False, color="k", lw=1.2))
    ax.set_title(f"UVOT {nm}: 2011–12 stack − 2017–24.3 ref\nΔ at star = {a.get('delta_sigma', np.nan):+.1f}σ; "
                 f"3σ < {a.get('lim3_mag_AB', np.nan):.2f} AB (M>{a.get('lim3_absmag', np.nan):.1f})", fontsize=8)
    ax.set_xlabel('ΔRA ["]')
# GALEX light curve
ax = fig.add_subplot(gs[1, :2])
for band, col, off in [("FUV", "tab:blue", -0.01), ("NUV", "tab:red", 0.01)]:
    V = [v for v in g["visits"] if v.get(f"{band}_flux") is not None]
    t = np.array([v["decyear"] for v in V]) + off
    d = np.array([v[f"{band}_delta_cps"] for v in V]); e = np.array([v[f"{band}_delta_err_cps"] for v in V])
    cf = np.array([v[f"{band}_coadd_flux_same_ap"] for v in V])
    ais = np.array([v["visit"].startswith("AIS") for v in V])
    ax.errorbar(t[~ais], d[~ais] / cf[~ais], e[~ais] / cf[~ais], fmt="o", color=col, label=f"{band} NGA visits")
    ax.errorbar(t[ais], d[ais] / cf[ais], e[ais] / cf[ais], fmt="s", mfc="none", color=col, label=f"{band} AIS 110 s")
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("year"); ax.set_ylabel("(visit − coadd) / coadd at star, r=6\"")
ax.set_title("GALEX per-visit forced photometry at HSC 44261340 (all 2005.14–2008.06, inside 2004.4–2013.0)", fontsize=9)
ax.legend(fontsize=7, ncol=2)
# UVOT light curve
ax = fig.add_subplot(gs[1, 2:])
cols = {"UVW2": "tab:purple", "UVM2": "tab:blue", "UVW1": "tab:green", "U": "tab:orange"}
for nm, fu in uv["filters"].items():
    E = fu["epochs"]
    t = np.array([e["decyear"] for e in E]); s = np.array([e["delta_sigma"] for e in E])
    ax.plot(t, s, "o", ms=3, color=cols.get(nm, "k"), label=nm)
ax.axvspan(2004.4, 2013.0, color="0.9", zorder=0, label="disappearance window")
ax.axvline(Time(60411, format="mjd").decimalyear, color="k", ls=":", lw=0.8)
ax.text(Time(60411, format="mjd").decimalyear, 4.2, " SN 2024ggi", fontsize=7)
ax.axhline(3, color="r", lw=0.5, ls="--"); ax.axhline(-3, color="r", lw=0.5, ls="--")
ax.set_ylim(-6, 6)
ax.set_xlabel("year"); ax.set_ylabel("Δ at star vs 2017–2024.3 reference [σ]")
ax.set_title("Swift/UVOT per-epoch difference significance at the star (r=3\")", fontsize=9)
ax.legend(fontsize=7, ncol=3)
fig.suptitle("HSC 44261340 (NGC 3621): GALEX + Swift/UVOT search for UV activity", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "galex_uvot_figure.png"), dpi=130)

# combined JSON
out = {"target": "HSC 44261340, NGC 3621", "ra": T.ra.deg, "dec": T.dec.deg,
       "window": [2004.4, 2013.0],
       "galex": g, "swift_uvot": uv, "z0mgs": z0,
       "other_uv_epochs_from_MAST": open(os.path.join(HERE, "uv_other.txt")).read().splitlines()}
json.dump(out, open(os.path.join(HERE, "results.json"), "w"), indent=1, default=float)
print("ok")
