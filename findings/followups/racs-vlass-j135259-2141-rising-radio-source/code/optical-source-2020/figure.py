"""Figure: radio light curve with the 2020 optical detection, and the DECam z images around it.

Usage: python figure.py WORKDIR OUT.webp
Reads vlass_flux.csv, decam_diff.csv and the parent entry's radio_photometry.csv; images from WORKDIR/decam.
"""
import csv, glob, os, sys, warnings
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from scipy.ndimage import map_coordinates

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.join(HERE, "../../../../code/racs-vlass-j135259-2141-rising-radio-source/radio_photometry.csv")
RADIO, EVENT = (208.247003, -21.693155), 58889.25
INK, MUTED, GRID, BG = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
SER = [("0.89–0.94 GHz (ASKAP)", "#2a78d6", "o", (880, 950)), ("1.37 GHz (ASKAP)", "#eb6834", "s", (1360, 1370)),
       ("1.66 GHz (ASKAP)", "#1baf7a", "D", (1650, 1660)), ("3 GHz (VLASS, remeasured)", "#4a3aa7", "^", None)]
yr = lambda m: Time(m, format="mjd").decimalyear


def cut(fn, half=5.5, px=0.1):
    h = fits.open(fn)
    d, w = h[1].data.astype(float), WCS(h[1].header)
    t = Table.read(os.path.join(sys.argv[1], "tractor-2083m217.fits"))
    m = 22.5 - 2.5 * np.log10(np.clip(np.asarray(t["flux_z"]), 1e-3, None))
    x, y = w.all_world2pix(t["ra"], t["dec"], 0)
    s = np.asarray(t["type"] == "PSF") & (m > 16) & (m < 19.5) & (x > 40) & (y > 40) & (x < d.shape[1] - 40) & (y < d.shape[0] - 40)
    xy = np.c_[x[s], y[s]]
    sky = np.array([np.median(a.get_values(d)) for a in CircularAnnulus(xy, 19, 30).to_mask("center")])
    a = CircularAperture(xy, 2.5 / 0.262)
    zp = np.median((np.array(aperture_photometry(d, a)["aperture_sum"]) - sky * a.area) / np.asarray(t["flux_z"])[s])
    g = np.arange(-half, half + px / 2, px)
    E, N = np.meshgrid(g, g)
    X, Y = w.all_world2pix(RADIO[0] + E / 3600 / np.cos(np.radians(RADIO[1])), RADIO[1] + N / 3600, 0)
    ix, iy = int(X.mean()), int(Y.mean())
    return (map_coordinates(d, [Y, X], order=1) - np.median(d[iy - 60:iy + 60, ix - 60:ix + 60])) / zp


def main(work, out):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.edgecolor": GRID, "figure.facecolor": BG, "axes.facecolor": BG})
    fig = plt.figure(figsize=(10, 7.4))
    ax = fig.add_axes([.075, .47, .9, .47])
    P = [r for r in csv.DictReader(open(PARENT)) if r["included"] == "yes" and r["survey"] == "ASKAP" and "edge" not in r["epoch_label"] and "adj" not in r["epoch_label"]]
    for lab, col, mk, fr in SER:
        if fr:
            q = [(float(r["mjd"]), float(r["peak_mJy_beam"]), float(r["rms_mJy_beam"])) for r in P if fr[0] < float(r["freq_MHz"]) < fr[1]]
        else:
            q = [(Time(r["date"]).mjd, float(r["beamfit"] or r["forced"]), float(r["rms"])) for r in csv.DictReader(open(HERE + "/vlass_flux.csv"))]
        q = np.array(sorted(q))
        det = q[:, 1] > 3 * q[:, 2]
        ax.plot(yr(q[det, 0]), q[det, 1], color=col, lw=1.2, alpha=.45, zorder=2)
        ax.errorbar(yr(q[det, 0]), q[det, 1], q[det, 2], fmt=mk, color=col, ms=8, mec=BG, mew=1.2, elinewidth=1.4, label=lab, zorder=3)
        for m, f, e in q[~det]:
            u = max(f, 0) + 3 * e
            ax.plot(yr(m), u, marker="v", color=BG, mec=col, mew=1.6, ms=8, zorder=3)
    ax.axvline(yr(EVENT), color=INK, lw=1.4, ls=(0, (4, 3)), zorder=1)
    ax.annotate("New point source, z = 21.4\n2020 Feb 10 (DECam)", (yr(EVENT), 8.8), xytext=(8, 0), textcoords="offset points", va="top", color=INK)
    ax.set(xlim=(2019.2, 2025.2), ylim=(0, 9), ylabel="Flux density (mJy/beam)")
    ax.grid(axis="y", color=GRID, lw=.8); ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    ax.legend(loc="upper left", bbox_to_anchor=(.17, .8), frameon=False, fontsize=9.5, handletextpad=.3)
    ax.set_title("The optical source came two years before the first radio detection", loc="left", fontsize=12.5, fontweight="bold")
    ax.text(1, 1.02, "open triangles: 3σ limits", transform=ax.transAxes, ha="right", color=MUTED, fontsize=9)
    F = [glob.glob(f"{work}/decam/*{k}*")[0] for k in ("190714_031206", "190815_003145", "200210_055943", "240109_080028")]
    for i, f in enumerate(F):
        a = fig.add_axes([.075 + i * .229, .035, .213, .335])
        a.imshow(cut(f), origin="lower", cmap="Greys", vmin=-.02, vmax=.24, extent=[-5.5, 5.5, -5.5, 5.5], interpolation="nearest")
        a.invert_xaxis()
        for dx, dy in ((1, 0), (0, 1)):                 # gapped cross at the radio position
            for s in (-1, 1):
                a.plot([s * .7 * dx, s * 1.7 * dx], [s * .7 * dy, s * 1.7 * dy], color="#e34948", lw=1.6)
        a.set(xticks=[], yticks=[])
        d = Time(fits.getheader(f)["MJD-OBS"], format="mjd").datetime
        a.set_title(f"{d.year} {d:%b} {d.day}", fontsize=10.5, color=INK, fontweight="bold" if i == 2 else "normal")
        if i == 0:
            a.plot([4.7, 2.7], [-4.7, -4.7], color=INK, lw=2); a.text(3.7, -4.4, "2″", ha="center", color=INK)
    fig.text(.075, .415, "DECam z-band images, 11″ wide, north up, east left. Red ticks: radio position.", color=MUTED, fontsize=9.5)
    fig.savefig(out, dpi=110, pil_kwargs=dict(quality=85))


if __name__ == "__main__":
    main(*sys.argv[1:3])
