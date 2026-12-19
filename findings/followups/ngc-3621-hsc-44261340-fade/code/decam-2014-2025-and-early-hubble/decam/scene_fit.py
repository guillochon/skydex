"""Forced photometry of HSC 44261340 in ground-based frames using the 2003 HST/ACS image as a scene model.

For a ground frame D (prepared by decam_prep.py, with a Gaia-refined WCS) and an HST band
combination M (the 2003 pre-fade ACS images in f_nu units, linearly interpolated in wavelength to the ground
filter), we fit within a stamp around the target

    D = a * (K * M) + b0 + b1 x + b2 y + f * PSF(target)

where K is an elliptical Moffat kernel (fitted FWHM, beta, ellipticity, sub-pixel shift), and PSF(target) is the
same kernel at the target position.  Because M already contains the star at its 2003 brightness, f measures the
*change* of the star since 2003 in counts; a converts uJy to counts (an HST-scene zeropoint).  The constant
0.285" neighbour is in M and is therefore modelled at its 2003 brightness.

Noise: the same linear fit is repeated with the extra PSF placed at ~200 control positions in the stamp
(excluding 1.5" around the target); the robust std of those f values is the empirical 1-sigma (it includes
scene-model / colour-term / crowding systematics), and the formal pixel noise is reported too.

Output per frame: f (uJy), sigma (uJy), predicted star flux in that band (uJy, from log-lambda interpolation of
the 2003 HST AB mags), obs/pred = 1 + f/F_pred and its error, and the 3-sigma upper limit on the present flux.
usage: scene_fit.py prepfiles...  -> appends JSON lines to scene_fit_results.jsonl and writes stamps/<name>.npz"""
import sys, os, json, glob, warnings, numpy as np, psutil
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
warnings.filterwarnings("ignore")
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
RA, DEC = 169.553735, -32.828286
HERE = os.path.dirname(os.path.abspath(__file__))
ESO = os.path.join(HERE, "..", "..", "archive-sweep-2004-2013", "eso")  # 2003 HST cutouts, catalogue and Gaia list from the ESO analysis
os.makedirs(os.path.join(HERE, "stamps"), exist_ok=True)

# ---- filter effective wavelengths (um) ----
LAM = {"R_SPECIAL": 0.655, "V_BESS": 0.554, "I_BESS": 0.800, "B_BESS": 0.435, "v_HIGH": 0.555, "b_HIGH": 0.440, "FILT_530_25": 0.530, "FILT_485_37": 0.485,
       "FILT_691_55": 0.691, "HeI": 0.5876, "HeII": 0.4684, "HeII/6500": 0.4781, "H_Alpha": 0.6563,
       "H_Alpha/4500": 0.6665, "BB#Rc/162_ESO844": 0.652, "BB#V/89_ESO843": 0.540, "BB#B/123_ESO878": 0.451,
       "NB#Halpha/7_ESO856": 0.6588, "Rc/162": 0.652, "V/89": 0.540, "B/99": 0.456, "Halpha/7": 0.6588, "665/12": 0.6650, "NB#OIII/8_ESO859": 0.5023, "NB#665/12_ESO858": 0.6650,
       "DECam_g": 0.480, "DECam_r": 0.640, "DECam_i": 0.780, "DECam_z": 0.915, "DECam_Y": 0.990}
# 2003 HST AB mags of the star (parent checks.json); F435W only 1.1 sigma
HSTMAG = {"F435W": (0.4330, 28.998), "F555W": (0.5361, 25.876), "F814W": (0.8048, 23.164)}
# prediction only (not scene): ISAAC J = 21.62 Vega (2004.0) -> 22.53 AB, used to extrapolate beyond F814W for DECam z and Y
PREDMAG = dict(HSTMAG, J=(1.25, 22.53))

def star_pred_ab(lam):
    xs = np.log([v[0] for v in PREDMAG.values()]); ys = np.array([v[1] for v in PREDMAG.values()])
    return float(np.interp(np.log(lam), xs, ys))

def ujy(ab): return 10**((23.9 - ab)/2.5)

def hst_cutout(band, half_arcsec=75):
    """Cut a 150" box around the target from the 2003 HAP-SVM drizzled image (hst_full/) and cache it in hst/."""
    out = os.path.join(ESO, "hst", f"cut2003_{band}.fits")
    if os.path.exists(out): return out
    os.makedirs(os.path.join(ESO, "hst"), exist_ok=True)
    f = glob.glob(os.path.join(ESO, "hst_full", f"hst_9492_08_acs_wfc_{band.lower()}_j8d708_drc.fits"))[0]
    from astropy.nddata import Cutout2D
    hd = fits.open(f, memmap=True); H0 = hd[0].header; H = hd[1].header; w = WCS(H)
    c = Cutout2D(hd[1].data, w.world_to_pixel_values(RA, DEC), int(2*half_arcsec/0.04), wcs=w)
    hh = c.wcs.to_header()
    for k in ("PHOTFLAM", "PHOTPLAM", "PHOTFNU", "BUNIT", "PHOTZPT"):
        if k in H: hh[k] = H[k]
        elif k in H0: hh[k] = H0[k]
    hh["EXPTIME"] = H0.get("EXPTIME"); hh["DATE-OBS"] = H0.get("DATE-OBS"); hh["SRCFILE"] = os.path.basename(f)
    fits.PrimaryHDU(c.data.astype(np.float32), hh).writeto(out, overwrite=True)
    return out

_HCACHE = {}
def load_hst(band):
    if band in _HCACHE: return _HCACHE[band]
    f = hst_cutout(band)
    hd = fits.open(f)
    img = hd[0].data.astype(float); H = hd[0].header
    photfnu = H.get("PHOTFNU")
    if photfnu is None:
        photfnu = H["PHOTFLAM"] * H["PHOTPLAM"]**2 / 2.99792458e18 * 1e23  # Jy per (e/s)
    if "/S" not in H.get("BUNIT", "ELECTRONS/S").upper():
        img = img / H["EXPTIME"]
    img = np.nan_to_num(img) * photfnu * 1e6  # uJy per HST pixel
    _HCACHE[band] = (img, WCS(H), f)
    return _HCACHE[band]

def hst_model(lam):
    """Linear interpolation in lambda between bracketing HST bands (uJy/pixel), plus the weights used."""
    bands = [("F435W", 0.4330), ("F555W", 0.5361), ("F814W", 0.8048)]
    if lam <= 0.5361: (b1, l1), (b2, l2) = bands[0], bands[1]
    else: (b1, l1), (b2, l2) = bands[1], bands[2]
    t = np.clip((np.log(lam) - np.log(l1)) / (np.log(l2) - np.log(l1)), 0, 1)
    i1, w1, _ = load_hst(b1); i2, w2, _ = load_hst(b2)
    assert i1.shape == i2.shape
    return (1 - t) * i1 + t * i2, w1, {b1: 1 - t, b2: t}

def resample(model, wm, wd, x0, y0, n, ss):
    """Sample HST model onto a supersampled grid of the ground frame (stamp origin x0,y0, n x n ground pixels, ss sub-pixels)."""
    g = (np.arange(n*ss) + 0.5)/ss - 0.5
    gx, gy = np.meshgrid(x0 + g, y0 + g)
    ra, dec = wd.all_pix2world(gx, gy, 0)
    mx, my = wm.all_world2pix(ra, dec, 0)
    # flux per sub-pixel = surface brightness * sub-pixel area / hst pixel area
    a_d = abs(np.linalg.det(wd.pixel_scale_matrix)) / ss**2; a_m = abs(np.linalg.det(wm.pixel_scale_matrix))
    # area-average with a small box to avoid aliasing: average 3x3 HST pixels sampled at offsets
    hstpix = np.sqrt(a_m); subpix = np.sqrt(a_d)
    k = max(1, int(round(subpix / hstpix)))
    acc = np.zeros_like(gx)
    offs = (np.arange(k) - (k-1)/2)
    for ox in offs:
        for oy in offs:
            acc += map_coordinates(model, [my + oy, mx + ox], order=1, mode="constant")
    return acc / k**2 * (a_d / a_m)

def moffat(n, ss, xc, yc, fwhm, beta, e1, e2):
    """Normalised elliptical Moffat on a supersampled grid; fwhm in ground pixels; centre in sub-pixel coordinates."""
    y, x = np.mgrid[0:n*ss, 0:n*ss]
    x = (x - xc)/ss; y = (y - yc)/ss
    alpha = fwhm / (2*np.sqrt(2**(1/beta) - 1))
    # shear
    q = np.array([[1 + e1, e2], [e2, 1 - e1]])
    u = q[0, 0]*x + q[0, 1]*y; v = q[1, 0]*x + q[1, 1]*y
    p = (1 + (u**2 + v**2)/alpha**2)**(-beta)
    return p / p.sum()

def binss(a, ss): n = a.shape[0]//ss; return a.reshape(n, ss, n, ss).sum(axis=(1, 3))

def fit_frame(f, half=48, ss=4, nctrl=250, verbose=True):
    hd = fits.open(f); D = hd[0].data.astype(float); H = hd[0].header; wd = WCS(H)
    filt = H.get("HIERARCH ESO INS FILT1 NAME") or H.get("FILTER")
    lam = LAM[filt]
    tx, ty = [float(v) for v in wd.all_world2pix(RA, DEC, 0)]
    n = 2*half
    x0, y0 = int(round(tx)) - half, int(round(ty)) - half
    ys0, xs0 = max(0, y0), max(0, x0)
    stamp = np.full((n, n), np.nan)
    sub = D[ys0:y0+n, xs0:x0+n]
    stamp[ys0-y0:ys0-y0+sub.shape[0], xs0-x0:xs0-x0+sub.shape[1]] = sub
    M, wm, weights = hst_model(lam)
    Mss = resample(M, wm, wd, x0, y0, n, ss)
    gain = H.get("HIERARCH ESO DET OUT1 CONAD")
    gain = 1/gain if gain else 1.0
    good = np.isfinite(stamp)
    yy, xx = np.mgrid[0:n, 0:n]
    txs, tys = (tx - x0 + 0.5)*ss - 0.5, (ty - y0 + 0.5)*ss - 0.5  # target in sub-pixel coords
    def design(p, extra_xy=None):
        dx, dy, fwhm, beta, e1, e2 = p
        nk = 31  # kernel box in ground pixels (+-3.7")
        ker = moffat(nk, ss, (nk*ss-1)/2 + dx*ss, (nk*ss-1)/2 + dy*ss, fwhm, beta, e1, e2)
        conv = binss(fftconvolve(Mss, ker, mode="same"), ss)
        cols = [conv, np.ones((n, n)), (xx - half)/half, (yy - half)/half]
        return cols
    def resid(p, w8):
        cols = design(p)
        A = np.array([c[good] for c in cols]).T
        coef, *_ = np.linalg.lstsq(A * w8[:, None], stamp[good] * w8, rcond=None)
        return (stamp[good] - A @ coef) * w8
    w8 = np.ones(good.sum())
    p0 = [0.0, 0.0, max(2.0, H.get("HIERARCH ESO TEL AMBI FWHM START", 0.8)/0.25), 3.0, 0.0, 0.0]
    lb = [-3, -3, 1.2, 1.5, -0.3, -0.3]; ub = [3, 3, 12, 8, 0.3, 0.3]
    for it in range(3):
        r = least_squares(resid, p0, args=(w8,), bounds=(lb, ub), x_scale=[0.2, 0.2, 0.3, 0.5, 0.05, 0.05], diff_step=1e-3)
        p0 = r.x
        res = resid(p0, np.ones(good.sum()))
        s = 1.4826*np.median(np.abs(res - np.median(res)))
        w8 = (np.abs(res) < 5*s).astype(float)  # clip cosmic rays / bad pixels / model failures
    dx, dy, fwhm, beta, e1, e2 = p0
    cols = design(p0)
    # PSF at target and at control positions
    def psf_at(xs, ys):
        ker = moffat(n, ss, xs + dx*ss, ys + dy*ss, fwhm, beta, e1, e2)
        return binss(ker, ss)
    def lin(extra):
        A = np.array([c[good] for c in cols] + [extra[good]]).T
        W = w8
        coef, *_ = np.linalg.lstsq(A * W[:, None], stamp[good] * W, rcond=None)
        resid = stamp[good] - A @ coef
        # formal error with per-pixel variance from Poisson model (sky+source) + scatter normalisation
        var = np.maximum(A[:, :4] @ coef[:4], 1) / gain
        chi2nu = np.sum(W * resid**2 / var) / (W.sum() - A.shape[1])
        cov = np.linalg.inv((A * (W / var)[:, None]).T @ A) * chi2nu
        return coef, np.sqrt(np.diag(cov)), resid
    Pt = psf_at(txs, tys)
    coef, err, resid_t = lin(Pt)
    a = coef[0]; f_cnt = coef[4]; ferr_formal = err[4]
    # control positions: random within stamp, > 6 px from edges, > 1.5" from target
    rng = np.random.default_rng(1)
    scale = 3600*np.sqrt(abs(np.linalg.det(wd.pixel_scale_matrix)))
    ctrl = []
    tries = 0
    while len(ctrl) < nctrl and tries < 5000:
        tries += 1
        cx, cy = rng.uniform(8, n-8, 2)
        if np.hypot(cx - (tx - x0), cy - (ty - y0))*scale < 1.5: continue
        if not np.all(np.isfinite(stamp[int(cy)-3:int(cy)+4, int(cx)-3:int(cx)+4])): continue
        c, e, _ = lin(psf_at((cx + 0.5)*ss - 0.5, (cy + 0.5)*ss - 0.5))
        ctrl.append(c[4])
    ctrl = np.array(ctrl)
    sig_glob = 1.4826*np.median(np.abs(ctrl - np.median(ctrl)))
    # local controls: 0.8"-4" from the target, i.e. inside the same crowded OB association (captures local scene-model
    # mismatch, e.g. nebular emission or colour terms that the stamp-wide controls average away)
    loc = []
    for r_as in np.arange(0.8, 4.01, 0.4):
        nphi = int(max(6, 2*np.pi*r_as/0.5))
        for phi in np.linspace(0, 2*np.pi, nphi, endpoint=False):
            cx = (tx - x0) + r_as/scale*np.cos(phi); cy = (ty - y0) + r_as/scale*np.sin(phi)
            if not (4 < cx < n-4 and 4 < cy < n-4): continue
            if not np.all(np.isfinite(stamp[int(cy)-2:int(cy)+3, int(cx)-2:int(cx)+3])): continue
            c, e, _ = lin(psf_at((cx + 0.5)*ss - 0.5, (cy + 0.5)*ss - 0.5))
            loc.append(c[4])
    loc = np.array(loc)
    sig_loc = 1.4826*np.median(np.abs(loc - np.median(loc))) if len(loc) > 10 else np.nan
    loc_median = float(np.median(loc)/a) if len(loc) else np.nan
    sig_emp = np.nanmax([sig_glob, sig_loc])
    # local control (within 6" of target) - crowding-specific
    # conversion counts -> uJy: model unit is uJy, so counts per uJy = a
    f_ujy = f_cnt / a; sig_ujy = sig_emp / a; sigf_ujy = ferr_formal / a
    pred_ab = star_pred_ab(lam); F_pred = ujy(pred_ab)
    # flux of the star as included in the linear-interpolated scene (for reference)
    F_lin = sum(wt * ujy(HSTMAG[b][1]) for b, wt in weights.items())
    F_now = F_lin + f_ujy  # present-epoch flux estimate (uJy)
    # ---- empirical calibration on constant field stars from the 2003 HST catalogue ----
    cal = []
    catf = os.path.join(ESO, "hst2003_catalog_13arcsec.csv")
    if os.path.exists(catf):
        from astropy.table import Table
        cat = Table.read(catf)
        for s in cat:
            if not (1.5 < s["sep"] < 10.5 and s["F814W"] < 24.5 and s["nn_arcsec"] > 0.3): continue
            sx, sy = [float(v) for v in wd.all_world2pix(s["ra"], s["dec"], 0)]
            px, py = sx - x0, sy - y0
            if not (8 < px < n-8 and 8 < py < n-8): continue
            if not np.all(np.isfinite(stamp[int(py)-3:int(py)+4, int(px)-3:int(px)+4])): continue
            c, e, _ = lin(psf_at((px + 0.5)*ss - 0.5, (py + 0.5)*ss - 0.5))
            mags = {b: float(s[b]) for b in ("F435W", "F555W", "F814W")}
            Flin_i = sum(wt * ujy(mags[b]) for b, wt in weights.items())
            xs_ = np.log([HSTMAG[b][0] for b in mags]); ys_ = np.array([mags[b] for b in mags])
            pred_i = ujy(float(np.interp(np.log(lam), xs_, ys_)))
            cal.append(dict(sep=float(s["sep"]), V=mags["F555W"], I=mags["F814W"], VI=mags["F555W"] - mags["F814W"],
                            now=float(Flin_i + c[4]/a), pred=float(pred_i), ratio=float((Flin_i + c[4]/a)/pred_i)))
    out_cal = None
    if cal:
        cr = np.array([c["ratio"] for c in cal]); vi = np.array([c["VI"] for c in cal]); pr = np.array([c["pred"] for c in cal])
        sel = (vi > 1.5) & (pr > 0.5*F_pred)  # red constant stars at least half the target predicted flux
        if sel.sum() < 5: sel = vi > 1.0
        med_r = float(np.median(cr[sel])); sc_r = float(1.4826*np.median(np.abs(cr[sel] - med_r)))
        out_cal = dict(n_all=int(len(cal)), n_red=int(sel.sum()), median_ratio_red=med_r, mad_ratio_red=sc_r,
                       median_ratio_all=float(np.median(cr)), stars=cal)
    out = dict(file=os.path.basename(f), filter=filt, lam_um=lam, date=H.get("DATE-OBS"), mjd=H.get("MJD-OBS"), exptime=H.get("EXPTIME"),
               edge_arcsec_y=float(min(ty, D.shape[0]-1-ty, tx, D.shape[1]-1-tx))*scale, nan_frac_core=float(np.mean(~np.isfinite(stamp[half-6:half+6, half-6:half+6]))),
               fwhm_arcsec=float(fwhm*scale), beta=float(beta), shift_px=[float(dx), float(dy)], counts_per_uJy=float(a),
               zp_ab_1s=float(23.9 + 2.5*np.log10(a / H.get("EXPTIME", 1.0))),
               delta_f_uJy=float(f_ujy), sigma_emp_uJy=float(sig_ujy), sigma_formal_uJy=float(sigf_ujy), snr_delta=float(f_ujy/sig_ujy),
               F_scene_star_uJy=float(F_lin), F_pred_uJy=float(F_pred), pred_ab=pred_ab,
               F_now_uJy=float(F_now), obs_over_pred=float(F_now/F_pred), obs_over_pred_err=float(sig_ujy/F_pred),
               F_now_3sig_upper_uJy=float(max(F_now, 0) + 3*sig_ujy), lim3_ab=float(23.9 - 2.5*np.log10(3*sig_ujy)),
               signif_vs_present=float((F_now - F_pred)/sig_ujy), signif_vs_gone=float(F_now/sig_ujy), n_ctrl=int(len(ctrl)), sigma_global_uJy=float(sig_glob/a), sigma_local_uJy=float(sig_loc/a), n_local=int(len(loc)), local_ctrl_median_uJy=loc_median, hst_weights=weights, calib=out_cal)
    if out_cal:
        # target ratio divided by the field-star ratio for red constant stars; error = target sigma (+) star-to-star scatter
        rc = out["obs_over_pred"] / out_cal["median_ratio_red"]
        ec = np.hypot(out["obs_over_pred_err"], out_cal["mad_ratio_red"] / np.sqrt(max(out_cal["n_red"], 1))) / out_cal["median_ratio_red"]
        out.update(obs_over_pred_cal=float(rc), obs_over_pred_cal_err=float(ec), z_cal_vs_present=float((rc - 1)/ec), z_cal_vs_gone=float(rc/ec))
        if verbose: print("   field-star calibration: %d stars (%d red), median now/pred red=%.2f (MAD %.2f), all=%.2f -> target obs/pred(cal)=%.2f+-%.2f"
                          % (out_cal["n_all"], out_cal["n_red"], out_cal["median_ratio_red"], out_cal["mad_ratio_red"], out_cal["median_ratio_all"], rc, ec))
    np.savez_compressed(os.path.join(HERE, "stamps", out["file"].replace(".fits", ".npz")), data=stamp,
                        model=a*cols[0] + coef[1]*cols[1] + coef[2]*cols[2] + coef[3]*cols[3], psf=Pt*a, f=f_cnt, tx=tx-x0, ty=ty-y0, scale=scale)
    if verbose:
        print("%s %-12s fwhm=%.2f\" d=%+.3f+-%.3f uJy (formal %.3f) pred=%.3f (AB %.2f) now=%.3f obs/pred=%.2f+-%.2f  [%+.1f sig vs present, %+.1f vs gone] lim3=%.2f edge=%.1f\""
              % (out["file"][:30], filt, out["fwhm_arcsec"], f_ujy, sig_ujy, sigf_ujy, F_pred, pred_ab, F_now, out["obs_over_pred"], out["obs_over_pred_err"],
                 (F_now - F_pred)/sig_ujy, F_now/sig_ujy, out["lim3_ab"], out["edge_arcsec_y"]))
    return out

if __name__ == "__main__":
    res = []
    for f in sys.argv[1:]:
        try: o = fit_frame(f)
        except Exception as ex:
            import traceback; traceback.print_exc(); continue
        res.append(o)
        with open(os.path.join(HERE, "scene_fit_results.jsonl"), "a") as fh: fh.write(json.dumps(o) + "\n")
