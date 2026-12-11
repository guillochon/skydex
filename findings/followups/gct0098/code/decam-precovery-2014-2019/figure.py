"""Figure for the GCT0098 precovery follow-up.

    python figure.py fit_new.json new_obs.psv gct0098.psv decam_meas.json classify_new.json out.png [hsc_meas.json HSC_DIR]

Top: (a) sky path 2014-2025 with the discovery positions and the precoveries; (b) residuals of the joint N-body fit;
(c) barycentric a and q of the nominal orbit over 10 Myr. Bottom: stamps of the precoveries (51 x 51 CCD pixels: 13" for
DECam, 8.6" for HSC; ticks = prediction of the discovery-arc orbit for DECam, of the arc plus DECam for HSC;
circle = fitted position).
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from astropy.time import Time  # noqa: E402

import nbody as NB  # noqa: E402
import predict as P  # noqa: E402

fit = json.load(open(sys.argv[1]))
new = NB.read_psv(sys.argv[2])
old = NB.read_psv(sys.argv[3])
meas = {m["file"].replace(".fits.fz", ""): m for m in json.load(open(sys.argv[4])) if m.get("status") == "measured"}
cls = json.load(open(sys.argv[5]))
STAMPS = [("c4d_141230_065854_ooi_r_ls9", "2014-12-30 r DECam"), ("c4d_141230_070410_ooi_g_ls9", "2014-12-30 g DECam"),
          ("c4d_181016_085457_ooi_z_ls9", "2018-10-16 z DECam"), ("c4d_181104_070735_ooi_r_ls9", "2018-11-04 r DECam"),
          ("c4d_181230_061536_ooi_z_ls9", "2018-12-30 z DECam"), ("c4d_190306_010325_ooi_r_ls9", "2019-03-06 r DECam")]
if len(sys.argv) > 7:
    from pathlib import Path
    for m in json.load(open(sys.argv[7])):
        if m.get("status") == "measured":
            m["path"] = (Path(sys.argv[8]) / m["path"]).as_posix()
            meas[m["file"]] = m
    STAMPS += [("CORR-0158142-008.fits", "2018-12-12 i HSC"), ("CORR-0168196-041.fits", "2019-03-10 r HSC 30 s"),
               ("CORR-0172214-015.fits", "2019-04-03 i HSC"), ("CORR-0172842-058.fits", "2019-04-05 r HSC")]

plt.rcParams.update({"font.size": 9})
NS = (len(STAMPS) + 1) // 2 if len(STAMPS) > 6 else len(STAMPS)
NR = 2 if len(STAMPS) > 6 else 1
fig = plt.figure(figsize=(12, 7.2 + 2.0 * (NR - 1)))
G = fig.add_gridspec(1 + NR, 1, height_ratios=[1.35] + [1] * NR, hspace=0.3)
gs = G[0].subgridspec(1, 6, wspace=0.55)
gst = [G[1 + j].subgridspec(1, NS, wspace=0.15) for j in range(NR)]

# (a) sky path
ax = fig.add_subplot(gs[0, 0:2])
tt = Time(np.arange(Time("2014-10-01").jd, Time("2025-04-01").jd, 3.0), format="jd")
ra, de, *_ = P.clone_track(fit, tt, n=0)
ax.plot(ra[:, 0], de[:, 0], color="0.75", lw=0.8, zorder=1, label="fitted orbit (geocentric)")
ax.scatter(old["ra"], old["dec"], s=10, color="#1f77b4", zorder=2, label=f"discovery arc, {len(old['ra'])} pos. 2020-25")
hsc = np.asarray(new["stn"]) == "T09"
ax.scatter(new["ra"][~hsc], new["dec"][~hsc], s=22, color="#d62728", marker="D", zorder=3,
           label=f"DECam precoveries, {(~hsc).sum()} pos. 2014-19")
if hsc.any():
    ax.scatter(new["ra"][hsc], new["dec"][hsc], s=26, facecolor="none", edgecolor="#ff7f0e", marker="s", zorder=4,
               label=f"HSC precoveries, {hsc.sum()} pos. 2018-19")
ax.invert_xaxis()
ax.set_xlabel("RA (deg)")
ax.set_ylabel("Dec (deg)")
ax.set_title("(a) sky path")
ax.legend(fontsize=7, loc="lower left")

# (b) residuals
ax = fig.add_subplot(gs[0, 2:4])
R = fit["residuals"]
t = Time([r["time_utc"] for r in R]).decimalyear
dra = np.array([r["dRAcosDec"] for r in R])
dde = np.array([r["dDec"] for r in R])
isnew = np.array([Time(r["time_utc"]).jd < Time("2020-01-15").jd for r in R])
ishsc = np.array([r["stn"] == "T09" for r in R])
for m, c, lab in ((~isnew, "#1f77b4", "discovery arc"), (isnew & ~ishsc, "#d62728", "DECam"), (ishsc, "#ff7f0e", "HSC")):
    if not m.any():
        continue
    ax.scatter(t[m], dra[m], s=12, color=c, marker="o", label=f"{lab}: RA")
    ax.scatter(t[m], dde[m], s=14, color=c, marker="x", label=f"{lab}: Dec")
ax.axhline(0, color="0.5", lw=0.6)
ax.set_ylim(-0.45, 0.62)
ax.set_xlabel("year")
ax.set_ylabel("O - C (arcsec)")
ax.set_title(f"(b) residuals, {len(R)} positions, rms {fit['rms_arcsec']:.3f}\"")
ax.legend(fontsize=6, ncol=3, loc="upper left")

# (c) dynamics
ax = fig.add_subplot(gs[0, 4:6])
trk = np.loadtxt(sys.argv[5].replace(".json", "_nominal_track.csv"), delimiter=",", skiprows=1)
ty, a, q = trk[:, 0], trk[:, 1], trk[:, 2]
ax.plot(ty, a, color="#2ca02c", lw=0.6, label="barycentric a (nominal)")
ax.set_xlabel("time (Myr)")
ax.set_ylabel("a (AU)", color="#2ca02c")
ax2 = ax.twinx()
ax2.plot(ty, q, color="#9467bd", lw=0.6)
ax2.set_ylabel("q (AU)", color="#9467bd")
ax2.set_ylim(25, 40)
n = cls["clones"] + 1
ax.set_title(f"(c) 10 Myr: {cls['labels'].get('scattering', 0)}/{n} orbits scattering")

# stamps
for k, (key, lab) in enumerate(STAMPS):
    ax = fig.add_subplot(gst[k // NS][0, k % NS])
    m = meas[key]
    im = np.load(m["path"].replace(".fits", ".stamp.npy"))
    med = np.nanmedian(im)
    sig = 1.4826 * np.nanmedian(np.abs(im - med))
    ax.imshow(im, origin="lower", cmap="gray_r", vmin=med - 2 * sig, vmax=med + 5 * sig, interpolation="nearest")
    px, py = m["stamp_pred_xy"]
    fx, fy = m["stamp_fit_xy"]
    ax.add_patch(plt.Circle((fx, fy), 6, fill=False, color="#d62728", lw=1))
    ax.plot([px, px], [py + 9, py + 14], color="#1f77b4", lw=1)
    ax.plot([px - 14, px - 9], [py, py], color="#1f77b4", lw=1)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"{lab}  S/N {m['snr_fit']:.1f}", fontsize=8)
fig.text(0.5, 0.06 if NR > 1 else 0.02, "Single exposures: DECam (DECaLS, NOIRLab prop. 2014B-0404), 13\" stamps; Subaru HSC "
         "(HSC-SSP PDR3 Wide), 8.6\" stamps; CCD pixel axes.\nBlue ticks: position predicted from the 2020-2025 arc alone (DECam) or with the DECam "
         "points added (HSC); red circle: fitted source.", ha="center", fontsize=8)
fig.suptitle("GCT0098: DECam and Subaru HSC precoveries 2014-2019 extend the arc from 5.0 to 10.1 years", fontsize=11)
fig.savefig(sys.argv[6], dpi=110, bbox_inches="tight")
