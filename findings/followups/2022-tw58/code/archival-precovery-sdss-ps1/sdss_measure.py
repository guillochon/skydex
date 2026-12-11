"""Find and measure 2022 TW58 on SDSS frames (runs 7220, 7243, 7265; camcol 3).

Time: frame header TAI is the time of row 0; row y is read y * (35.82 s / 1361 rows) later
(1361 rows between frame starts). The mid-exposure of a source is taken as its row's read time minus half the
53.9 s drift time across the CCD. -> sdss_meas.json, sdss_stamps.png
"""
import bz2, glob, json, math, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import orbitlib as O
import astrom as A

fit = np.load(sys.argv[1])
FR_DT = 1361 / (35.82)      # rows per second, from consecutive frame TAIs (4704775913.33 - 4704775877.51)
HALF_EXP = 53.907456 / 2
out, stamps = [], []
for f in sorted(glob.glob("sdss/frame-[gruiz]-*.fits.bz2")):
    with fits.open(bz2.open(f)) as h:
        img = h[0].data.astype(float); hd = h[0].header
    w = WCS(hd)
    band = hd["FILTER"].strip()
    tai0 = hd["TAI"] / 86400.0                  # MJD TAI of row 0
    # iterate: time depends on the row of the prediction
    t = Time(tai0, format="mjd", scale="tai")
    for _ in range(2):
        tu = Time([t.utc.jd], format="jd", scale="utc")
        uv, _, _ = O.predict(fit["state"][None], float(fit["t0"]), tu, O.observer_bary(tu, "645"))
        pra, pdec = O.radec(uv[0, 0])
        px, py = w.all_world2pix(pra, pdec, 0)
        t = Time(tai0 + (py / FR_DT - HALF_EXP) / 86400.0, format="mjd", scale="tai")
    if not (10 < px < img.shape[1] - 10 and 10 < py < img.shape[0] - 10):
        continue
    noise = 1.4826 * np.median(np.abs(img[int(py) - 60:int(py) + 60, int(px) - 60:int(px) + 60] -
                                       np.median(img[int(py) - 60:int(py) + 60, int(px) - 60:int(px) + 60])))
    stars = A.gaia_at_epoch(A.gaia_cone(round(float(pra), 3), round(float(pdec), 3), 0.07), t.jyear)
    # PSF sigma from bright stars via the header WCS
    sx, sy = w.all_world2pix(stars[:, 0], stars[:, 1], 0)
    sig = [c["sigma"] for x, y, g in zip(sx, sy, stars[:, 2]) if 15 < g < 18.5
           for c in [A.centroid(img, x, y, n=6, noise=noise)] if c and c["snr"] > 30]
    s_psf = float(np.median(sig)) if sig else 1.4
    try:
        to_sky, sol = A.local_solution(img, w, stars, float(pra), float(pdec), s_psf, noise, gmin=15, gmax=20.5, rmax_arcsec=250)
    except RuntimeError as e:
        print(f, e); continue
    # object: PSF fit at fixed width, starting at the prediction
    c = A.centroid(img, float(px), float(py), n=5, sfix=s_psf, noise=noise)
    rec = dict(file=f.split("/")[-1].split("\\")[-1], band=band, utc=t.utc.isot, mjd_utc=float(t.utc.mjd),
               pred_ra=float(pra), pred_dec=float(pdec), psf_sigma_pix=s_psf, n_ref=sol["n_ref"], ref_rms=sol["rms"],
               noise=float(noise))
    if c:
        ra, dec, esol = to_sky(c["x"], c["y"])
        e_c = math.hypot(c["ex"], c["ey"]) / math.sqrt(2) * sol["scale"]
        de, dn = O.tangent_offsets(ra, dec, float(pra), float(pdec))
        mag = 22.5 - 2.5 * math.log10(c["flux"]) if c["flux"] > 0 else None
        rec.update(ra=ra, dec=dec, sig_centroid=e_c, sig_sol=esol, snr=c["snr"], mag=mag,
                   off_e=float(de), off_n=float(dn))
    out.append(rec)
    stamps.append((rec, img[int(py) - 40:int(py) + 41, int(px) - 40:int(px) + 41].copy(), noise))
    print(f"{rec['file']:32s} {band} {rec['utc'][:19]} nref {sol['n_ref']:3d} rms {sol['rms']:.3f} psf {s_psf:.2f} "
          + (f"snr {rec['snr']:5.1f} mag {rec['mag'] if rec['mag'] else 0:6.2f} off {rec['off_e']:+.2f} {rec['off_n']:+.2f} "
             f"sig {rec['sig_centroid']:.3f}" if 'snr' in rec else "no fit"))
json.dump(out, open("sdss_meas.json", "w"), indent=1)

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
n = len(stamps); nc = 5; nr = math.ceil(n / nc)
fig, axs = plt.subplots(nr, nc, figsize=(2.2 * nc, 2.3 * nr))
for ax, (rec, s, nz) in zip(axs.ravel(), stamps):
    ax.imshow(s, origin="lower", cmap="gray_r", vmin=-2 * nz, vmax=5 * nz)
    ax.plot(40, 40, "+", color="r", ms=14, mew=0.6, alpha=.6)
    ax.set_title(f"{rec['file'][6:21]} {rec['band']}", fontsize=7); ax.set_xticks([]); ax.set_yticks([])
for ax in axs.ravel()[n:]:
    ax.axis("off")
plt.tight_layout(); plt.savefig("sdss_stamps.png", dpi=110)
