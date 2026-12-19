"""One-page figure: (top) the most informative ESO epochs as data / 2003-HST scene model (star at its 2003 brightness) /
residual stamps; (bottom) present-epoch flux relative to the 2003-based prediction vs time for every dataset."""
import json, glob, os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
import scene_fit as sf
HERE = os.path.dirname(os.path.abspath(__file__))
frames = []
for fn in ("scene_fit_results.jsonl", "scene_fit_wfi.jsonl", "scene_fit_prefade.jsonl"):
    frames += [json.loads(l) for l in open(os.path.join(HERE, fn))]
ds = json.load(open(os.path.join(HERE, "eso_photometry_by_dataset.json")))

def best(filt, night):
    L = [o for o in frames if o["filter"] == filt and o["date"].startswith(night)]
    return min(L, key=lambda o: o["sigma_emp_uJy"])
panels = [("I_BESS", "1999-04-16", "FORS1 I 1999.29 (pre-fade check)"),
          ("BB#Rc/162_ESO844", "2008-02-15", "WFI Rc 2008.12"),
          ("FILT_691_55", "2009-04-25", "FORS2 691/55 2009.31"),
          ("R_SPECIAL", "2009-12-14", "FORS2 R_SPECIAL 2009.95 (chip edge)"),
          ("v_HIGH", "2010-03-12", "FORS2 v_HIGH 2010.19")]
fig = plt.figure(figsize=(11, 13.5))
gs = fig.add_gridspec(len(panels) + 1, 4, height_ratios=[1]*len(panels) + [1.9], hspace=0.35, wspace=0.08)
# HST reference cutout
img, w, _ = sf.load_hst("F814W")
tx, ty = [float(v) for v in w.world_to_pixel_values(sf.RA, sf.DEC)]
h = int(3.0/0.04)
for i, (filt, night, title) in enumerate(panels):
    o = best(filt, night)
    z = np.load(os.path.join(HERE, "stamps", o["file"].replace(".fits", ".npz")))
    data, model, psf, sc = z["data"], z["model"], z["psf"], float(z["scale"])
    cx, cy = float(z["tx"]), float(z["ty"])
    r = int(round(3.0/sc)); x0, y0 = int(round(cx)) - r, int(round(cy)) - r
    cut = lambda a: a[max(y0, 0):y0 + 2*r + 1, max(x0, 0):x0 + 2*r + 1]
    sig = o["sigma_emp_uJy"] * o["counts_per_uJy"]  # 1-sigma point-source amplitude in counts
    psfpk = psf.max() / o["counts_per_uJy"]  # peak fraction per uJy*counts
    pixsig = sig * psf.max() / o["counts_per_uJy"]  # approx per-pixel equivalent of 1 sigma at the PSF peak
    star2003 = o["F_scene_star_uJy"] * psf
    resid = data - model                     # what is left relative to the 2003 scene (star at 2003 level)
    resid_nostar = data - (model - star2003)  # star removed from the model: shows any flux at the position now
    vmin, vmax = np.nanpercentile(cut(data), [2, 99.7])
    ext = [-3, 3, -3, 3]
    if i == 0:
        ax = fig.add_subplot(gs[i, 0]); hst = img[int(ty) - h:int(ty) + h + 1, int(tx) - h:int(tx) + h + 1]
        ax.imshow(hst, origin="lower", cmap="gray_r", vmin=np.percentile(hst, 2), vmax=np.percentile(hst, 99.5), extent=ext)
        ax.set_title("HST/ACS F814W 2003.09 (reference)", fontsize=8)
        ax.add_patch(plt.Circle((0, 0), 0.6, fill=False, color="orange", lw=1)); ax.set_xticks([]); ax.set_yticks([])
    else:
        ax = fig.add_subplot(gs[i, 0]); ax.axis("off")
        d = [x for x in ds if x["filter"] == filt and x["night"] == night][0]
        ax.text(0.0, 0.5, "%s\n%d frame(s), %.0f s, FWHM %.2f\"\nF_now = %.2f +- %.2f uJy\npred (2003) = %.2f uJy (AB %.2f)\nobs/pred = %.2f +- %.2f\n%s"
                % (title, d["n_frames"], d["exptime_s"], d["fwhm_arcsec"], d["F_now_uJy"], d["sigma_uJy"], d["F_pred_uJy"], d["pred_ab"],
                   d["obs_over_pred"], d["obs_over_pred_err"], d["verdict"]), fontsize=7.5, va="center", transform=ax.transAxes)
    for j, (a, lab) in enumerate(((data, "data"), (model, "2003 scene model\n(star at 2003 flux)"), (resid_nostar, "data - scene w/o star"))):
        ax = fig.add_subplot(gs[i, j + 1])
        if j < 2: ax.imshow(cut(a), origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax, extent=ext)
        else:
            rr = cut(data - model - o["delta_f_uJy"]*psf); rr = rr[np.isfinite(rr)]
            s = 1.4826*np.median(np.abs(rr - np.median(rr)))
            ax.imshow(cut(a)/s, origin="lower", cmap="RdBu_r", vmin=-4, vmax=4, extent=ext)
        ax.set_xticks([]); ax.set_yticks([])
        ax.add_patch(plt.Circle((0, 0), 0.6, fill=False, color="orange", lw=1))
        if i == 0 or j == 0: ax.set_title(f"{title}\n{lab}" if j == 0 else lab, fontsize=7.5)
        elif j > 0 and i > 0: ax.set_title(lab if i == 1 else "", fontsize=7.5)
# light-curve panel
ax = fig.add_subplot(gs[-1, :])
cols = {"red": "C3", "vis": "C2", "blue": "C0", "nb": "0.6"}
def kind(d):
    if d.get("nebular_line_filter"): return "nb"
    if d["lam_um"] > 0.6: return "red"
    if d["lam_um"] > 0.5: return "vis"
    return "blue"
for d in ds:
    if d["obs_over_pred_err"] > 2.5: continue
    k = kind(d)
    ax.errorbar(d["decimal_year"] + (0.03 if k == "vis" else 0), d["obs_over_pred"], d["obs_over_pred_err"], fmt="o" if k != "nb" else "s",
                color=cols[k], ms=5 if k != "nb" else 4, alpha=1 if k != "nb" else 0.5, capsize=2)
    ax.annotate(d["filter"].replace("BB#", "").replace("NB#", "").split("_ESO")[0], (d["decimal_year"], d["obs_over_pred"]), fontsize=6,
                xytext=(4, 3), textcoords="offset points", color=cols[k])
ax.axhline(1, color="k", lw=0.8, ls="--"); ax.axhline(0, color="k", lw=0.8)
ax.axvspan(2004.4, 2013.0, color="gold", alpha=0.15, label="published window 2004.4-2013.0")
for x, lab in ((2003.09, "HST 2003 (present)"), (2004.04, "ISAAC 2004.0 (present)"), (2013.0, "ISAAC 2013.0 (gone)")):
    ax.axvline(x, color="0.5", lw=0.6, ls=":"); ax.text(x, 2.3, lab, rotation=90, fontsize=6.5, va="top", ha="right", color="0.3")
ax.set_ylim(-2.6, 2.4); ax.set_xlim(1998.8, 2013.5)
ax.text(2007.0, 1.85, "WFI Rc 2008.12: 0.15+-0.26 of 2003 flux", fontsize=7, color="C3", ha="center")
ax.set_xlabel("year"); ax.set_ylabel("present flux / 2003-based prediction")
ax.plot([], [], "o", color="C3", label="red broad/medium band (R, 691/55, I)"); ax.plot([], [], "o", color="C2", label="V-like (v_HIGH, V, 530/25)")
ax.plot([], [], "o", color="C0", label="blue (pred. flux tiny)"); ax.plot([], [], "s", color="0.6", label="nebular-line filters (Halpha, [OIII], HeI/II, Hbeta): HST continuum model lacks the lines - unreliable")
ax.legend(fontsize=7, loc="lower left", ncol=2)
ax.set_title("HSC 44261340 in ESO imaging: scene-model forced photometry (1 = 2003 brightness, 0 = gone)", fontsize=9)
fig.suptitle("NGC 3621 HSC 44261340 - ESO archive epochs 1999-2010 (stamps 6\"x6\", circle r=0.6\")", fontsize=11, y=0.995)
fig.savefig(os.path.join(HERE, "eso_figure.png"), dpi=130, bbox_inches="tight")
print("wrote eso_figure.png")
