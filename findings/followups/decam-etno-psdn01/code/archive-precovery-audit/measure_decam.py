"""Measure PSDN01 on every cached DECam CCD (fetch_decam.py) at the position predicted by the 12-observation W84 fit.

Per exposure:
  1. Mid-exposure UTC = MJD-OBS + EXPTIME/2. Predicted topocentric (W84) RA/Dec from the N-body clone cloud.
  2. Astrometry: Gaia DR3 stars (G 15.5-21, RUWE < 1.4) within 3' moved to the epoch with their proper motions;
     each star centroided with a 2-D Gaussian; a local affine correction of the CP TPV WCS (shift if < 8 stars),
     3-sigma clipped; its residual RMS / sqrt(N) is the WCS error.
  3. Photometry: Gaussian PSF of the median star width. PSF-fit fluxes of PS1 DR2 stars (r/i/z/g 16-21) give the
     zero point. Forced PSF flux at the predicted pixel; the noise is the robust scatter of the same forced flux at
     400 decoy positions in the stamp away from sources (an empirical S/N that includes correlated noise).
  4. If forced S/N >= 3: free 2-D Gaussian fit (fixed width) near the prediction -> position and its error
     (fit covariance with the empirical noise, plus the WCS error, in quadrature).
  5. Static check: the Legacy Surveys DR10 coadd flux at the same position (a star or galaxy there would show).
  6. Decoys: the fraction of decoy positions with forced S/N above the target's (chance of a noise or static peak).

    python measure_decam.py TRACK.npz EXPOSURES.json CACHE_DIR OUT.json STAMP_DIR
"""
import io, json, math, sys, time, urllib.parse, urllib.request
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import trackeph as T

trk = T.Track(sys.argv[1])
T.patch_p9watch(trk.pv.shape[1])
from p9watch import decam, precovery as P

exps = json.load(open(sys.argv[2]))
cache = Path(sys.argv[3]); outp = Path(sys.argv[4]); sdir = Path(sys.argv[5]); sdir.mkdir(parents=True, exist_ok=True)
PIX = 0.263
UA = {"User-Agent": "precovery-check"}
KNOWN = {"815150": "W84_815150_c25", "815738": "W84_815738_c44", "815761": "W84_815761_c25", "928614": "W84_928614_c21",
         "932707": "W84_932707_c37", "958680": "W84_958680_c29", "1178936": "W84_1178936_c35",
         "1264466": "W84_1264466_c06", "1364004": "W84_1364004_c30", "1364033": "W84_1364033_c30",
         "1365593": "W84_1365593_c29", "1365622": "W84_1365622_c29"}


def http(url, data=None, timeout=300, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as f:
                return f.read()
        except Exception as e:
            err = e
            time.sleep(5 * (k + 1))
    raise err


def gaia(ra, dec, rad_deg, cachef):
    if cachef.exists():
        return json.loads(cachef.read_text())
    q = ("SELECT ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, ruwe, ref_epoch FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.5f})) AND phot_g_mean_mag < 21.5")
    body = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="json", QUERY=q)).encode()
    d = json.loads(http("https://gea.esac.esa.int/tap-server/tap/sync", body))
    cols = [c["name"] for c in d["metadata"]]
    rows = [dict(zip(cols, r)) for r in d["data"]]
    cachef.write_text(json.dumps(rows))
    return rows


def ps1(ra, dec, rad_deg, cachef):
    if cachef.exists():
        return json.loads(cachef.read_text())
    cols = "[raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag]"
    url = (f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json?ra={ra:.6f}&dec={dec:.6f}"
           f"&radius={rad_deg:.5f}&nDetections.gte=5&columns={cols}&pagesize=5000")
    d = json.loads(http(url))
    rows = [dict(zip([c["name"] for c in d["info"]], r)) for r in d["data"]]
    cachef.write_text(json.dumps(rows))
    return rows


def gfit(img, x0, y0, s, half=7, free_s=False):
    """2-D Gaussian (fixed or free width) + constant on a box: (x, y, amp, bg, s, cov, resid_rms)."""
    xi, yi = int(round(x0)), int(round(y0))
    if not (half <= xi < img.shape[1] - half and half <= yi < img.shape[0] - half):
        return None
    b = img[yi - half:yi + half + 1, xi - half:xi + half + 1]
    if not np.all(np.isfinite(b)):
        return None
    yy, xx = np.mgrid[yi - half:yi + half + 1, xi - half:xi + half + 1]

    def model(p):
        sw = p[4] if free_s else s
        return p[2] * np.exp(-((xx - p[0]) ** 2 + (yy - p[1]) ** 2) / (2 * sw * sw)) + p[3]
    p0 = [x0, y0, max(b.max() - np.median(b), 1e-3), np.median(b)] + ([s] if free_s else [])
    lo = [x0 - 3, y0 - 3, -np.inf, -np.inf] + ([0.5] if free_s else [])
    hi = [x0 + 3, y0 + 3, np.inf, np.inf] + ([8] if free_s else [])
    try:
        r = least_squares(lambda p: (model(p) - b).ravel(), p0, bounds=(lo, hi))
    except Exception:
        return None
    J = r.jac
    res = r.fun
    dof = max(res.size - len(p0), 1)
    s2 = float(res @ res / dof)
    try:
        cov = np.linalg.inv(J.T @ J) * s2
    except np.linalg.LinAlgError:
        return None
    return np.r_[r.x, s] if not free_s else r.x, cov, math.sqrt(s2)


def forced(img, x, y, s, bgr=(12, 18)):
    """PSF-weighted flux of a Gaussian (sigma s) at (x, y), local annulus background. Flux = sum(D P)/sum(P^2)."""
    h = 20
    xi, yi = int(round(x)), int(round(y))
    if not (h <= xi < img.shape[1] - h and h <= yi < img.shape[0] - h):
        return np.nan
    b = img[yi - h:yi + h + 1, xi - h:xi + h + 1]
    yy, xx = np.mgrid[yi - h:yi + h + 1, xi - h:xi + h + 1]
    r = np.hypot(xx - x, yy - y)
    ann = b[(r >= bgr[0]) & (r <= bgr[1])]
    ann = ann[np.isfinite(ann)]
    if ann.size < 50:
        return np.nan
    bg = np.median(ann)
    Pm = np.exp(-r ** 2 / (2 * s * s)) / (2 * math.pi * s * s)
    m = r <= 3 * s + 1
    d = b[m] - bg
    if not np.all(np.isfinite(d)):
        return np.nan
    return float(np.sum(d * Pm[m]) / np.sum(Pm[m] ** 2))


results = []
for e in exps:
    f = cache / (e["file"].replace(".fits.fz", "") + ".npz")
    expnum = None
    rec = dict(file=e["file"], band=e["band"], exptime=e["exptime"])
    if not f.exists():
        alt = list(cache.glob(e["file"] + ".*"))
        rec["status"] = alt[0].suffix[1:] if alt else "not_fetched"
        results.append(rec); print(rec, flush=True); continue
    z = np.load(f)
    img = z["img"].astype(float)
    h0 = json.loads(str(z["h0"])); h1 = json.loads(str(z["h1"]))
    expnum = str(int(float(h0.get("EXPNUM", 0))))
    mjd_mid = float(h0["MJD-OBS"]) + float(h0["EXPTIME"]) / 2 / 86400
    from astropy.time import Time
    utc = Time(mjd_mid, format="mjd", scale="utc").isot
    jd, obs, pv, ra, dec, delta = trk.radec([utc], "W84")
    pra, pdec = float(ra[0, 0]), float(dec[0, 0])
    dx_cl = ((ra[0, 1:] - pra + 180) % 360 - 180) * math.cos(math.radians(pdec)) * 3600
    dy_cl = (dec[0, 1:] - pdec) * 3600
    w = decam.TPV(h1)
    x, y = w.pix(pra, pdec)
    ny, nx = img.shape
    rec.update(expnum=expnum, ccd=h1.get("CCDNUM"), extname=h1.get("EXTNAME"), propid=h0.get("PROPID"),
               utc_mid=utc, mjd_mid=mjd_mid, pred_ra=pra, pred_dec=pdec, pred_sig=[float(np.std(dx_cl)), float(np.std(dy_cl))],
               x=float(x), y=float(y), known=KNOWN.get(expnum), exptime=float(h0["EXPTIME"]))
    edge = min(x, y, nx - 1 - x, ny - 1 - y)
    rec["edge_pix"] = float(edge)
    if edge < 20:
        rec["status"] = "edge_or_off_chip"
        results.append(rec); print(rec, flush=True); continue
    sat = float(h1.get("SATURATE", 4e4))
    bad = ~np.isfinite(img) | (img >= 0.9 * sat)
    sky = np.nanmedian(img[max(0, int(y) - 300):int(y) + 300, max(0, int(x) - 300):int(x) + 300])
    im = img - sky
    im[bad] = np.nan
    # --- Gaia astrometry
    g = gaia(pra, pdec, 0.05, sdir / f"gaia_{expnum}.json")
    dt_yr = (mjd_mid - 57388.5) / 365.25   # DR3 epoch 2016.0 = MJD 57388.5
    meas = []
    for s0 in g:
        if s0["ruwe"] is None or s0["ruwe"] > 1.4 or not (15.5 < s0["phot_g_mean_mag"] < 21):
            continue
        pmra, pmdec = s0["pmra"] or 0.0, s0["pmdec"] or 0.0
        gra = s0["ra"] + pmra * dt_yr / 3.6e6 / math.cos(math.radians(s0["dec"]))
        gde = s0["dec"] + pmdec * dt_yr / 3.6e6
        sx, sy = w.pix(gra, gde)
        r = gfit(im, float(sx), float(sy), 1.5, half=7, free_s=True)
        if r is None:
            continue
        p, cov, rr = r
        if p[2] <= 0 or not (0.8 < p[4] < 5) or np.nanmax(img[int(round(p[1])) - 2:int(round(p[1])) + 3, int(round(p[0])) - 2:int(round(p[0])) + 3]) > 0.8 * sat:
            continue
        mra, mde = w.sky(p[0], p[1])
        meas.append(dict(x=p[0], y=p[1], s=p[4], amp=p[2], g=s0["phot_g_mean_mag"],
                         dra=float(((mra - gra + 180) % 360 - 180) * math.cos(math.radians(gde)) * 3600),
                         dde=float((mde - gde) * 3600), ex=math.sqrt(max(cov[0, 0], 0)) * PIX))
    rec["n_gaia_fit"] = len(meas)
    if len(meas) < 4:
        rec["status"] = "too_few_gaia"
        results.append(rec); print(rec, flush=True); continue
    M = np.array([[m["x"] - x, m["y"] - y] for m in meas])
    D = np.array([[m["dra"], m["dde"]] for m in meas])
    keep = np.ones(len(meas), bool)
    affine = len(meas) >= 8
    for _ in range(5):
        A = np.c_[np.ones(keep.sum()), M[keep]] if affine else np.ones((keep.sum(), 1))
        coef = [np.linalg.lstsq(A, D[keep, k], rcond=None)[0] for k in range(2)]
        Afull = np.c_[np.ones(len(M)), M] if affine else np.ones((len(M), 1))
        R = np.stack([D[:, k] - Afull @ coef[k] for k in range(2)], 1)
        rms = np.sqrt(np.mean(R[keep] ** 2, 0))
        new = np.all(np.abs(R) < 3 * np.maximum(rms, 0.02), 1)
        if (new == keep).all():
            break
        keep = new
    corr = np.array([coef[0][0], coef[1][0]])      # correction (measured - Gaia) at the target pixel, arcsec
    wcs_err = rms / math.sqrt(max(keep.sum() - (3 if affine else 1), 1))
    rec.update(gaia_used=int(keep.sum()), gaia_rms=rms.tolist(), wcs_corr=corr.tolist(), wcs_err=wcs_err.tolist(),
               affine=affine)
    s_psf = float(np.median([m["s"] for m in np.array(meas)[keep]]))
    rec["fwhm_arcsec"] = 2.3548 * s_psf * PIX
    # --- photometric zero point from PS1
    band = e["band"]
    pc = ps1(pra, pdec, 0.05, sdir / f"ps1_{expnum}.json")
    zps = []
    for s0 in pc:
        mag = s0.get(f"{band}MeanPSFMag")
        if mag is None or mag < 0 or not (16 < mag < 21):
            continue
        sx, sy = w.pix(s0["raMean"], s0["decMean"])
        if not (25 <= sx < nx - 25 and 25 <= sy < ny - 25):
            continue
        if np.nanmax(img[int(sy) - 3:int(sy) + 4, int(sx) - 3:int(sx) + 4]) > 0.8 * sat:
            continue
        fl = forced(im, float(sx), float(sy), s_psf)
        if np.isfinite(fl) and fl > 0:
            zps.append(mag + 2.5 * math.log10(fl))
    zps = np.array(zps)
    if len(zps) >= 5:
        med = np.median(zps); mad = 1.4826 * np.median(np.abs(zps - med))
        zz = zps[np.abs(zps - med) < 3 * max(mad, 0.02)]
        zp, zp_err = float(np.median(zz)), float(1.2533 * np.std(zz) / math.sqrt(len(zz)))
    else:
        zp, zp_err = float(h0.get("MAGZERO", 25)) + 2.5 * math.log10(float(h0["EXPTIME"])), 0.1
    rec.update(zp=zp, zp_err=zp_err, n_zp=int(len(zps)))
    # --- decoys: forced flux at random source-free positions
    sig0 = P._robust_sigma(im[max(0, int(y) - 300):int(y) + 300, max(0, int(x) - 300):int(x) + 300])
    src = ndimage.binary_dilation(np.nan_to_num(im) > 4 * sig0, iterations=6) | ndimage.binary_dilation(bad, iterations=3)
    rng = np.random.default_rng(int(expnum))
    dec_f = []
    tries = 0
    while len(dec_f) < 400 and tries < 6000:
        tries += 1
        xx = x + rng.uniform(-280, 280); yy = y + rng.uniform(-280, 280)
        if math.hypot(xx - x, yy - y) < 15 or not (25 <= xx < nx - 25 and 25 <= yy < ny - 25):
            continue
        if src[int(round(yy)) - 3:int(round(yy)) + 4, int(round(xx)) - 3:int(round(xx)) + 4].any():
            continue
        fl = forced(im, xx, yy, s_psf)
        if np.isfinite(fl):
            dec_f.append(fl)
    dec_f = np.array(dec_f)
    noise = P._robust_sigma(dec_f)
    f0 = forced(im, float(x), float(y), s_psf)
    snr = f0 / noise if noise > 0 else np.nan
    rec.update(forced_flux=f0, forced_noise=noise, snr_forced=snr, n_decoys=int(len(dec_f)),
               decoy_frac_above=float(np.mean(dec_f / noise >= snr)) if np.isfinite(snr) else None,
               mag_forced=(zp - 2.5 * math.log10(f0)) if f0 > 0 else None,
               mag_err=(1.0857 / snr) if snr > 0 else None, depth5=zp - 2.5 * math.log10(5 * noise))
    gd = [math.hypot((s0["ra"] - pra) * math.cos(math.radians(pdec)), s0["dec"] - pdec) * 3600 for s0 in g]
    pd_ = [math.hypot((s0["raMean"] - pra) * math.cos(math.radians(pdec)), s0["decMean"] - pdec) * 3600 for s0 in pc]
    rec["nearest_gaia_arcsec"] = min(gd) if gd else None
    rec["nearest_ps1_arcsec"] = min(pd_) if pd_ else None
    rec["source_mask_at_target"] = bool(src[int(round(y)) - 2:int(round(y)) + 3, int(round(x)) - 2:int(round(x)) + 3].any())
    # --- static check: Legacy Surveys DR10 coadd at the predicted position (same band)
    try:
        ht, tm = decam.ls_template(pra, pdec, band, 64, "ls-dr10")
        tw = P.TanWCS(ht)
        tx, ty = tw.pix(pra, pdec)
        tmz = tm - np.nanmedian(tm)
        sig_t = P._robust_sigma(tmz)
        ft = forced(tmz, float(tx), float(ty), 1.3 / 2.3548 / 0.262)
        dts = []
        for _ in range(200):
            xx, yy = rng.uniform(22, 42), rng.uniform(22, 42)
            v = forced(tmz, xx, yy, 1.3 / 2.3548 / 0.262)
            if np.isfinite(v):
                dts.append(v)
        rec["ls_template_mag"] = (25 - 2.5 * math.log10(ft)) if ft > 0 else None
        rec["ls_template_snr"] = float(ft / P._robust_sigma(np.array(dts))) if dts else None
    except Exception as ex:
        rec["ls_template_snr"] = None
        rec["ls_template_err"] = str(ex)[:100]
    # --- centroid
    if np.isfinite(snr) and snr >= 3.0:
        r = gfit(im, float(x), float(y), s_psf, half=6)
        if r is not None and r[0][2] > 0 and math.hypot(r[0][0] - x, r[0][1] - y) < 2.9:
            p, cov, rr = r
            mra, mde = w.sky(p[0], p[1])
            ra_c = mra - corr[0] / 3600 / math.cos(math.radians(mde))
            de_c = mde - corr[1] / 3600
            err_ra = math.hypot(math.sqrt(cov[0, 0]) * PIX, wcs_err[0])
            err_de = math.hypot(math.sqrt(cov[1, 1]) * PIX, wcs_err[1])
            # floor for faint sources: sqrt(2) sigma_psf / SNR
            floor = math.sqrt(2) * s_psf * PIX / max(snr, 1)
            err_ra, err_de = max(err_ra, floor), max(err_de, floor)
            rec.update(cen_x=float(p[0]), cen_y=float(p[1]), ra=float(ra_c), dec=float(de_c), err_ra=err_ra, err_dec=err_de,
                       off_pred=[float(((ra_c - pra + 180) % 360 - 180) * math.cos(math.radians(pdec)) * 3600),
                                 float((de_c - pdec) * 3600)])
    # stamp PNG
    st = im[int(y) - 40:int(y) + 41, int(x) - 40:int(x) + 41]
    s_ = P._robust_sigma(st)
    if st.size and np.isfinite(s_):
        P.write_png(sdir / f"decam_{expnum}_{band}.png", st, -2 * s_, 6 * s_, scale=3, mark=(x - (int(x) - 40), y - (int(y) - 40)))
        np.save(sdir / f"stamp_{expnum}.npy", st.astype(np.float32))
    rec["status"] = "measured"
    results.append(rec)
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items() if k in (
        "file", "expnum", "band", "utc_mid", "snr_forced", "mag_forced", "depth5", "off_pred", "err_ra", "known",
        "decoy_frac_above", "ls_template_snr", "gaia_used", "gaia_rms", "fwhm_arcsec", "edge_pix")}, flush=True)
outp.write_text(json.dumps(results, indent=1, default=float))
