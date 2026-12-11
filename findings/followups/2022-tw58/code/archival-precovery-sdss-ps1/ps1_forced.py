"""PS1 warps: list the warps at the predicted position in each season with PS1 data (the epochs SSOIS lists),
cut 2' stamps, subtract the same sky cell's stack (both scaled to ZP 25),
and measure a fixed-width PSF at the prediction (position free within the box). Astrometry: local linear
solution on Gaia DR3 stars in the (unsubtracted) warp. Time: MJD-OBS + EXPTIME/2.
    python ps1_forced.py FIT.npz -> ps1_forced.json
"""
import json, math, sys, time
from pathlib import Path
import numpy as np
from astropy.time import Time
from scipy import ndimage
import ps1util as U                          # noqa: E402
import orbitlib as O                          # noqa: E402
import predict as P                           # noqa: E402
import astrom as A                            # noqa: E402

fit = sys.argv[1]
SIZE = 480
seasons = [55276, 55290, 55510, 55590, 55650, 55860, 55910, 55950, 56000, 56015, 56225, 56313, 56358, 56600, 56645, 56676, 56709, 56737]
warps, seen = [], set()
lst = Path("ps1_warps.json")
if lst.exists():
    warps = json.load(open(lst))
else:
    for m in seasons:
        row = P.run(fit, [m + 2400000.5], "F51", nclone=20)[0]
        for f in U.files(row["ra"], row["dec"], "warp", "grizy"):
            if f["filter"] == "y" or U.exposure(f) in seen:
                continue
            seen.add(U.exposure(f)); warps.append(f)
        time.sleep(0.5)
    json.dump(warps, open(lst, "w"))
print(len(warps), "warps")
stacks, out, relist = {}, [], {}
for f in sorted(warps, key=lambda f: float(f["mjd"])):
    m0 = float(f["mjd"])
    row = P.run(fit, [m0 + 2400000.5], "F51", nclone=20)[0]
    try:
        hw, w, wcs = U.cutout(f["filename"], row["ra"], row["dec"], SIZE)
    except Exception as e:  # noqa
        # the same exposure's warp in the sky cell that holds the position at this epoch
        ck = (round(row["ra"], 2), round(row["dec"], 2), f["filter"])
        if ck not in relist:
            try:
                relist[ck] = U.files(row["ra"], row["dec"], "warp", f["filter"])
            except Exception:  # noqa
                relist[ck] = []
        alt = [g for g in relist[ck] if U.exposure(g) == U.exposure(f)]
        try:
            f = alt[0]
            hw, w, wcs = U.cutout(f["filename"], row["ra"], row["dec"], SIZE)
        except Exception as e2:  # noqa
            print("cut failed", f["shortname"], str(e2)[:80]); continue
    if np.isfinite(w).mean() < 0.5:
        continue
    mid = float(hw["MJD-OBS"]) + float(hw["EXPTIME"]) / 2 / 86400
    row = P.run(fit, [mid + 2400000.5], "F51", nclone=20)[0]
    key = (f["projcell"], f["subcell"], f["filter"])
    if key not in stacks:
        st = [s for s in U.files(row["ra"], row["dec"], "stack", f["filter"]) if s["projcell"] == f["projcell"] and s["subcell"] == f["subcell"]]
        stacks[key] = st[0]["filename"] if st else None
    if not stacks[key]:
        continue
    ht, tm, _ = U.cutout(stacks[key], row["ra"], row["dec"], SIZE)
    if tm.shape != w.shape:
        continue
    zw = U.zp_image(hw); zt = U.zp_image(ht)
    w25 = w * 10 ** (-0.4 * (zw - 25)); t25 = tm * 10 ** (-0.4 * (zt - 25))
    diff = (w25 - np.nanmedian(w25)) - (t25 - np.nanmedian(t25))
    x, y = (float(v) for v in wcs.all_world2pix(row["ra"], row["dec"], 0))
    noise = U.robust_sigma(diff[int(y) - 60:int(y) + 60, int(x) - 60:int(x) + 60])
    # PSF width from bright Gaia stars in the warp
    stars = A.gaia_at_epoch(A.gaia_cone(round(row["ra"], 3), round(row["dec"], 3), 0.035), Time(mid, format="mjd").jyear)
    sx, sy = wcs.all_world2pix(stars[:, 0], stars[:, 1], 0)
    wn = U.robust_sigma(w25)
    sg = [c["sigma"] for xx, yy, g in zip(sx, sy, stars[:, 2]) if 15 < g < 19
          for c in [A.centroid(np.nan_to_num(w25), xx, yy, n=8, noise=wn)] if c and c["snr"] > 30]
    if len(sg) < 3 or not np.isfinite(noise):
        continue
    s_psf = float(np.median(sg))
    c = A.centroid(np.nan_to_num(diff), float(x), float(y), n=int(max(5, 2.5 * s_psf)), sfix=s_psf, noise=noise)
    rec = dict(file=f["shortname"], band=f["filter"], mjd_mid=mid, utc=Time(mid, format="mjd").isot, exptime=float(hw["EXPTIME"]),
               pred_ra=row["ra"], pred_dec=row["dec"], x=float(x), y=float(y), psf_sigma_pix=s_psf, filename=f["filename"], psf_fwhm_arcsec=2.355 * s_psf * 0.25, noise=noise, V_pred=row["V"])
    if c:
        # astrometry through a local Gaia solution on the warp itself
        try:
            to_sky, sol = A.local_solution(np.nan_to_num(w25), wcs, stars, row["ra"], row["dec"], s_psf, wn, gmin=15, gmax=20.5, rmax_arcsec=55)
            ra, dec, esol = to_sky(c["x"], c["y"])
            de, dn = O.tangent_offsets(ra, dec, row["ra"], row["dec"])
            rec.update(ra=ra, dec=dec, snr=c["snr"], mag=25 - 2.5 * math.log10(c["flux"]) if c["flux"] > 0 else None,
                       sig_centroid=math.hypot(c["ex"], c["ey"]) / math.sqrt(2) * sol["scale"], sig_sol=esol,
                       n_ref=sol["n_ref"], ref_rms=sol["rms"], off_e=float(de), off_n=float(dn))
        except RuntimeError as e:
            rec["err"] = str(e)
    # forced flux exactly at the prediction (aperture-weighted PSF) for a non-detection limit
    yy, xx = np.mgrid[0:diff.shape[0], 0:diff.shape[1]]
    psf = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s_psf ** 2)); m = psf > 0.01
    dd = np.nan_to_num(diff)
    fl = float((dd[m] * psf[m]).sum() / (psf[m] ** 2).sum()) * 2 * math.pi * s_psf ** 2
    ef = noise * math.sqrt(1 / (psf[m] ** 2).sum()) * 2 * math.pi * s_psf ** 2
    rec.update(forced_flux=fl, forced_err=ef, forced_snr=fl / ef, lim5=25 - 2.5 * math.log10(5 * ef))
    out.append(rec)
    np.save(f"ps1cache/d_{f['shortname']}.npy", np.stack([diff[int(y) - 30:int(y) + 31, int(x) - 30:int(x) + 31]]) if
            30 < x < SIZE - 31 and 30 < y < SIZE - 31 else np.zeros((1, 61, 61)))
    print(f"{rec['utc'][:19]} {rec['band']} V {row['V']:.2f} lim5 {rec['lim5']:.2f} forced S/N {rec['forced_snr']:+5.1f}"
          + (f"  fit snr {rec['snr']:5.1f} mag {rec['mag'] or 0:.2f} off {rec['off_e']:+.2f} {rec['off_n']:+.2f} sig {rec['sig_centroid']:.2f}" if "off_e" in rec else ""),
          flush=True)
json.dump(out, open("ps1_forced.json", "w"), indent=1)
