"""Per-night PS1 stacks (shift-and-stack along a well-determined orbit): the difference stamps of one night (all g/r/i/z
exposures) are shifted so the predicted position of each is at the centre, scaled to V-equivalent flux with the
predicted colour offsets, and averaged with inverse-variance weights. The object is fitted in the stack (PSF
width = median of the exposures, position free); time = weighted mean mid-exposure; the position is the predicted
place at that time plus the fitted offset (the orbit moves the object < 0.01" from linear over one night).
Null: the same fit at 200 random off-centre positions in the same stacks gives the S/N distribution of noise.
    python ps1_stack.py FIT.npz -> ps1_stack.json, ps1_stack.png
"""
import json, math, sys
from pathlib import Path
import numpy as np
from scipy import ndimage
from astropy.time import Time
import ps1util as U                          # noqa: E402
import orbitlib as O                          # noqa: E402
import predict as P                           # noqa: E402
import astrom as A                            # noqa: E402

fit = sys.argv[1]
COL = dict(g=0.45, r=-0.20, i=-0.45, z=-0.55)     # band - V for 2022 TW58 (DECam/Rubin: g-r 0.7, r-i 0.3; V from H fit)
SIZE, HALF = 480, 25
rec = [r for r in json.load(open("ps1_forced.json")) if r["band"] in COL]
nights = {}
for r in rec:
    nights.setdefault(int(math.floor(r["mjd_mid"] - 0.5)), []).append(r)   # MJD night (Hawaii local night)
out, panels = [], []
rng = np.random.default_rng(4)
for n, rs in sorted(nights.items()):
    acc = np.zeros((2 * HALF + 1, 2 * HALF + 1)); wsum = np.zeros_like(acc); tw = 0; sw = 0; sig_psf = []; corr = []; nref = []; rrms = []
    for r in rs:
        d = np.load(f"ps1cache/d_{r['file']}.npy")[0]
        if not np.any(d):
            continue
        # recentre on the exact predicted pixel (stamp was cut at the integer pixel)
        fx, fy = r["x"] - int(r["x"]), r["y"] - int(r["y"])
        d = ndimage.shift(np.nan_to_num(d), (-(fy), -(fx)), order=1)[30 - HALF:30 + HALF + 1, 30 - HALF:30 + HALF + 1]
        g = 10 ** (-0.4 * (r["V_pred"] + COL[r["band"]] - 25))      # predicted flux (ZP 25) in this band
        dv = d / g * 10 ** (-0.4 * (r["V_pred"] - 25))                 # V-equivalent flux
        var = (r["noise"] / g * 10 ** (-0.4 * (r["V_pred"] - 25))) ** 2
        acc += dv / var; wsum += 1 / var; tw += r["mjd_mid"] / var; sw += 1 / var
        sig_psf.append(r["psf_sigma_pix"])
        # Gaia DR3 local solution on this warp: its correction to the warp WCS at the predicted pixel
        hw, w, wcs = U.cutout(r["filename"], r["pred_ra"], r["pred_dec"], SIZE)
        x0, y0 = wcs.all_world2pix(r["pred_ra"], r["pred_dec"], 0)
        w25 = np.nan_to_num(w * 10 ** (-0.4 * (U.zp_image(hw) - 25)))
        stars = A.gaia_at_epoch(A.gaia_cone(round(r["pred_ra"], 3), round(r["pred_dec"], 3), 0.035), Time(r["mjd_mid"], format="mjd").jyear)
        try:
            to_sky, sol = A.local_solution(w25, wcs, stars, r["pred_ra"], r["pred_dec"], r["psf_sigma_pix"],
                                           U.robust_sigma(w25), gmin=15, gmax=20.5, rmax_arcsec=55)
            ra_c, dec_c, esol = to_sky(float(x0), float(y0))
            cE, cN = O.tangent_offsets(ra_c, dec_c, r["pred_ra"], r["pred_dec"])
            corr.append((float(cE), float(cN), esol, 1 / var)); nref.append(sol["n_ref"]); rrms.append(sol["rms"])
        except RuntimeError:
            pass
    if sw == 0:
        continue
    stk = acc / wsum; tmid = tw / sw; s_psf = float(np.median(sig_psf))
    noise = U.robust_sigma(stk)
    if not np.isfinite(noise) or noise <= 0:
        continue
    c = A.centroid(stk, HALF, HALF, n=int(max(5, 2.5 * s_psf)), sfix=s_psf, noise=noise)
    # forced S/N at centre and null at random positions
    def forced(x, y):
        yy, xx = np.mgrid[0:stk.shape[0], 0:stk.shape[1]]
        p = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s_psf ** 2)); m = p > 0.01
        return float((stk[m] * p[m]).sum() / (p[m] ** 2).sum()) / (noise / math.sqrt((p[m] ** 2).sum()))
    fs = forced(HALF, HALF)
    nulls = [forced(*rng.uniform(4 * s_psf, 2 * HALF - 4 * s_psf, 2)) for _ in range(200)]
    nulls = [v for v in nulls if abs(v) < 50]
    row = P.run(fit, [tmid + 2400000.5], "F51", nclone=100)[0]
    o = dict(night_mjd=n, date=Time(tmid, format="mjd").iso[:16], mjd_mid=tmid, n_exp=len(sig_psf),
             bands="".join(sorted({r["band"] for r in rs})), V_pred=row["V"], forced_snr=fs,
             null_p50=float(np.median(nulls)), null_p99=float(np.percentile(nulls, 99)), null_frac_ge=float(np.mean(np.array(nulls) >= fs)),
             null_mad=float(1.4826 * np.median(np.abs(np.array(nulls) - np.median(nulls)))),
             lim5_V=25 - 2.5 * math.log10(5 * noise * 2 * math.pi * s_psf ** 2 / math.sqrt(4 * math.pi * s_psf ** 2) / math.sqrt(1)) if noise > 0 else None)
    if c and c["snr"] > 0:
        # offset in arcsec: warps are north-up east-left, 0.25"/pix
        dE, dN = -(c["x"] - HALF) * 0.25, (c["y"] - HALF) * 0.25
        C = np.array(corr) if corr else np.zeros((1, 4))
        cw = C[:, 3] / C[:, 3].sum() if corr else np.ones(1)
        cE, cN = float((C[:, 0] * cw).sum()), float((C[:, 1] * cw).sum())
        o.update(wcs_corr_E=cE, wcs_corr_N=cN, sol_sig=float(np.sqrt((cw ** 2 * C[:, 2] ** 2).sum())),
                 n_ref=int(np.median(nref)) if nref else 0, ref_rms=float(np.median(rrms)) if rrms else None)
        dE, dN = dE + cE, dN + cN
        ra, dec = A.tan_deproj(dE, dN, row["ra"], row["dec"])
        o.update(fit_snr=c["snr"], dE=dE, dN=dN, sig=math.hypot(c["ex"], c["ey"]) / math.sqrt(2) * 0.25,
                 ra=float(ra), dec=float(dec), V_meas=25 - 2.5 * math.log10(c["flux"]) if c["flux"] > 0 else None,
                 pred_ra=row["ra"], pred_dec=row["dec"])
    out.append(o); panels.append((o, stk, noise))
    np.save(f"ps1cache/stack_{n}.npy", stk)
    print(f"{o['date']} n={o['n_exp']:2d} {o['bands']:4s} V_pred {o['V_pred']:.2f} forced S/N {fs:+5.1f} (null p99 {o['null_p99']:.1f}, mad {o['null_mad']:.2f}, frac>= {o['null_frac_ge']:.3f})"
          + (f"  fit S/N {o['fit_snr']:.1f} V {o['V_meas'] or 0:.2f} off {o['dE']:+.2f} {o['dN']:+.2f} sig {o["sig"]:.2f} wcscorr {o["wcs_corr_E"]:+.3f} {o["wcs_corr_N"]:+.3f} nref {o["n_ref"]}" if "dE" in o else ""))
json.dump(out, open("ps1_stack.json", "w"), indent=1)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
nc = 6; nr = math.ceil(len(panels) / nc)
fig, axs = plt.subplots(nr, nc, figsize=(1.9 * nc, 2.0 * nr))
for ax, (o, s, nz) in zip(axs.ravel(), panels):
    ax.imshow(s, origin="lower", cmap="gray_r", vmin=-2.5 * nz, vmax=5 * nz)
    ax.set_title(f"{o['date'][:10]} {o['bands']} S/N {o['forced_snr']:.1f}", fontsize=7); ax.set_xticks([]); ax.set_yticks([])
for ax in axs.ravel()[len(panels):]:
    ax.axis("off")
plt.tight_layout(); plt.savefig("ps1_stack.png", dpi=100)
