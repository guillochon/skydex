"""Forced photometry, shift-and-stack and astrometry of ELS25A on the single OmegaCAM exposures (vst_reduce.py output).

Per exposure: scene.fit (Legacy Surveys DR10 static sources + background + the mover trailed over its own exposure),
'free' and 'fixed' variants; zero point from the same fit on isolated LS PSF stars (r 17.5-22.5) in the stamp.
Combined flux: inverse-variance mean over exposures (sigma_i = robust std of each exposure's null).
Null ("displaced paths"): the same track shifted by one random sky offset (5-75") in all
exposures, 1500 times; combined S/N and false-alarm probability from that distribution.
Stacks: residual stamps (static LS sources subtracted at catalogue flux, local background removed) resampled onto a
grid centred on the predicted place of each exposure (object frame) and, for comparison, on the mean sky place
(sky frame). Astrometry: a 2-D Gaussian (FWHM fixed to the mean seeing) fitted to the object-frame stack; offset
from the prediction, at the mean mid-exposure time.

python vst_phot.py TRACK.npz RED_DIR OUT_PREFIX [band]
"""
import glob, json, math, sys, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage
from scipy.optimize import curve_fit
sys.path.insert(0, str(Path(__file__).resolve().parent))
from els_track import NTrack
from forced import ls_cat
from scene import fit, gauss

warnings.simplefilter("ignore")
COL = {"g": 0.36, "r": -0.23, "i": -0.50}
rng = np.random.default_rng(31)
STAMP = 30.0       # arcsec half-size of the stacked stamps
GRID = 0.2         # arcsec per stack pixel


def track(tr, t0, t1, w):
    u = tr.clones(np.array([t0, (t0 + t1) / 2, t1]), 1)[0]
    ra = np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360
    dec = np.degrees(np.arcsin(u[:, 2]))
    xy = np.array([[float(v) for v in w.all_world2pix(a, d, 0)] for a, d in zip(ra, dec)])
    return ra, dec, xy


def main(track_npz, red, prefix, band="r"):
    tr = NTrack(track_npz, stn="309")
    files = sorted(glob.glob(str(Path(red) / "*_ccd.fits")))
    E = []
    for f in files:
        hd = fits.open(f)[0]
        w = WCS(hd.header)
        t0 = hd.header["MJD_STA"]
        t1 = t0 + hd.header["EXPTIME"] / 86400
        ra, dec, xy = track(tr, t0, t1, w)
        pix = math.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
        E.append(dict(file=Path(f).name, img=hd.data.astype(float), w=w, t0=t0, tm=hd.header["MJD_MID"], ra=ra, dec=dec, xy=xy,
                      pix=pix, fwhm=hd.header["FWHM_PIX"], ast_rms=hd.header["AST_RMS"]))
    ra_c, de_c = float(np.mean([e["ra"][1] for e in E])), float(np.mean([e["dec"][1] for e in E]))
    cat = ls_cat(ra_c, de_c, 2.0 / 60)
    V = float(tr.vmag(np.mean([e["tm"] for e in E]))[0])
    mag_pred = V + COL[band]
    for e in E:
        w, img = e["w"], e["img"]
        src = []
        for c in cat:
            x, y = (float(v) for v in w.all_world2pix(c["ra"], c["dec"], 0))
            f = c["flux"].get(band, 0)
            src.append(dict(x=x, y=y, type=c["type"], r_half=c.get("shape_r", 0.0), F_cat=0.0, mag=22.5 - 2.5 * math.log10(f) if f > 0 else 99))
        xy = np.array([[s["x"], s["y"]] for s in src])
        zps = []
        for i, s in enumerate(src):
            if s["type"] == "PSF" and 17.5 < s["mag"] < 22.5 and 30 < s["x"] < img.shape[1] - 30 and 30 < s["y"] < img.shape[0] - 30:
                if np.sort(np.hypot(xy[:, 0] - s["x"], xy[:, 1] - s["y"]))[1] * e["pix"] < 4:
                    continue
                F = fit(img, s["x"], s["y"], None, e["fwhm"], [o for j, o in enumerate(src) if j != i], e["pix"], band)
                if np.isfinite(F) and F > 0:
                    zps.append(s["mag"] + 2.5 * math.log10(F))
        e["zp"] = float(np.median(zps))
        e["n_zp"] = len(zps)
        e["zp_spread"] = float(1.4826 * np.median(np.abs(np.array(zps) - e["zp"])))
        for s in src:
            s["F_cat"] = 10 ** (-0.4 * (s["mag"] - e["zp"])) if s["mag"] < 90 else 0.0
        e["src"] = src
        cx, cy = e["xy"][1]
        e["rel"] = [((e["xy"][0][0] - cx, e["xy"][0][1] - cy), (e["xy"][2][0] - cx, e["xy"][2][1] - cy))]
    # null offsets (arcsec, E and N), shared by all exposures
    offs = []
    while len(offs) < 1500:
        o = rng.uniform(-75, 75, 2)
        if np.hypot(*o) > 5:
            offs.append(o)
    offs = np.array(offs)
    out = dict(V_pred=V, mag_pred=mag_pred, band=band, exposures=[], combined={})
    for variant in ("free", "fixed"):
        Fs, Ns = [], []
        for e in E:
            cx, cy = e["xy"][1]
            sc = 10 ** (0.4 * (e["zp"] - 25.0))           # flux scaled to zero point 25
            F = fit(e["img"], cx, cy, e["rel"], e["fwhm"], e["src"], e["pix"], band, fixed=(variant == "fixed")) / sc
            nl = []
            for oe, on in offs:
                a = e["ra"][1] + oe / 3600 / math.cos(math.radians(e["dec"][1]))
                d = e["dec"][1] + on / 3600
                x, y = (float(v) for v in e["w"].all_world2pix(a, d, 0))
                nl.append(fit(e["img"], x, y, e["rel"], e["fwhm"], e["src"], e["pix"], band, fixed=(variant == "fixed")) / sc)
            Fs.append(F)
            Ns.append(nl)
        Fs, Ns = np.array(Fs), np.array(Ns)
        ok = np.isfinite(Ns).all(0)
        Ns = Ns[:, ok]
        sig = 1.4826 * np.median(np.abs(Ns - np.median(Ns, 1, keepdims=True)), 1)
        wgt = 1 / sig ** 2
        Fc = float(np.sum(wgt * Fs) / wgt.sum())
        Nc = (wgt[:, None] * Ns).sum(0) / wgt.sum()
        sc_ = 1.4826 * np.median(np.abs(Nc - np.median(Nc)))
        Fp = 10 ** (-0.4 * (mag_pred - 25.0))
        # "clean" nulls: no LS DR10 source brighter than 23.0 in this band within 4" of the displaced place (the
        # prediction itself passes this test: its nearest such source is farther than 4")
        bright = np.array([[c["ra"], c["dec"]] for c in cat if c["flux"].get(band, 0) > 10 ** (-0.4 * (23.0 - 22.5))])
        e0 = E[0]
        ok_off = offs[ok]
        pa = e0["ra"][1] + ok_off[:, 0] / 3600 / math.cos(math.radians(e0["dec"][1]))
        pd = e0["dec"][1] + ok_off[:, 1] / 3600
        def mind(a, d):
            return np.min(np.hypot((bright[:, 0] - a) * math.cos(math.radians(d)), bright[:, 1] - d)) * 3600 if len(bright) else 99
        clean = np.array([mind(a, d) > 4 for a, d in zip(pa, pd)])
        target_clean = bool(mind(e0["ra"][1], e0["dec"][1]) > 4)
        Ncl = Nc[clean]
        scl = 1.4826 * np.median(np.abs(Ncl - np.median(Ncl)))
        out["combined"][variant + "_clean_null"] = dict(n_null=int(clean.sum()), target_clean=target_clean, sigma=float(scl),
                                                        snr=float((Fc - np.median(Ncl)) / scl), p_null=float(np.mean(Ncl >= Fc)),
                                                        null_max_snr=float((Ncl.max() - np.median(Ncl)) / scl))
        if variant == "fixed":
            np.savez_compressed(prefix + "_null.npz", offs=ok_off, Nc=Nc, clean=clean, Fc=Fc, sig=sig)
        out["combined"][variant] = dict(flux=Fc, sigma=float(sc_), snr=float((Fc - np.median(Nc)) / sc_), p_null=float(np.mean(Nc >= Fc)),
                                        n_null=int(len(Nc)), null_max_snr=float((Nc.max() - np.median(Nc)) / sc_),
                                        snr_expected=float(Fp / sc_), mag=float(25 - 2.5 * math.log10(Fc)) if Fc > 0 else None,
                                        mag_err=float(1.0857 * sc_ / Fc) if Fc > 0 else None,
                                        per_exposure_snr=[round(float(f / s), 2) for f, s in zip(Fs, sig)])
    for e in E:
        out["exposures"].append(dict(file=e["file"], mjd_start=e["t0"], mjd_mid=e["tm"], ra_pred=float(e["ra"][1]), dec_pred=float(e["dec"][1]),
                                     zp=e["zp"], n_zp=e["n_zp"], zp_spread=e["zp_spread"], fwhm_arcsec=e["fwhm"] * e["pix"], ast_rms_arcsec=e["ast_rms"]))
    # residual stamps and stacks
    n = int(STAMP / GRID)
    gy, gx = np.mgrid[-n:n + 1, -n:n + 1] * GRID      # arcsec offsets (N up, E left handled by sign below)
    obj, sky = [], []
    for e in E:
        img = e["img"].copy()
        cx, cy = e["xy"][1]
        box = int(STAMP / e["pix"]) + 30
        xi, yi = int(round(cx)), int(round(cy))
        sub = img[yi - box:yi + box + 1, xi - box:xi + box + 1].copy()
        ox, oy = xi - box, yi - box
        sp = e["fwhm"] / 2.3548
        for s in e["src"]:
            x, y = s["x"] - ox, s["y"] - oy
            if -20 < x < sub.shape[1] + 20 and -20 < y < sub.shape[0] + 20 and s["F_cat"] > 0:
                sub -= gauss(sub.shape, x, y, math.hypot(sp, s["r_half"] / e["pix"] / 1.177)) * s["F_cat"]
        sub -= ndimage.median_filter(sub, size=int(6 / e["pix"]))
        sub /= 10 ** (0.4 * (e["zp"] - 25.0))
        for frame, (a0, d0), lst in (("obj", (e["ra"][1], e["dec"][1]), obj), ("sky", (ra_c, de_c), sky)):
            a = a0 - gx / 3600 / math.cos(math.radians(d0))   # east to the left
            d = d0 + gy / 3600
            x, y = e["w"].all_world2pix(a.ravel(), d.ravel(), 0)
            lst.append(ndimage.map_coordinates(sub, [y.reshape(a.shape) - oy, x.reshape(a.shape) - ox], order=1, cval=np.nan))
    sig_e = np.array([1.4826 * np.nanmedian(np.abs(s - np.nanmedian(s))) for s in obj])
    wv = 1 / sig_e ** 2
    S_obj = np.nansum([s * w_ for s, w_ in zip(obj, wv)], 0) / wv.sum()
    S_sky = np.nansum([s * w_ for s, w_ in zip(sky, wv)], 0) / wv.sum()
    np.savez_compressed(prefix + "_stacks.npz", obj=S_obj, sky=S_sky, singles=np.array(obj), grid=GRID)
    # astrometry on the object-frame stack
    fw = float(np.mean([e["fwhm"] * e["pix"] for e in E])) / GRID
    m = 25
    c0 = n
    cut = S_obj[c0 - m:c0 + m + 1, c0 - m:c0 + m + 1]
    yy, xx = np.mgrid[-m:m + 1, -m:m + 1]
    sd = fw / 2.3548

    def g(xy, A, x0, y0, b):
        X, Y = xy
        return (A * np.exp(-((X - x0) ** 2 + (Y - y0) ** 2) / (2 * sd * sd)) + b).ravel()
    try:
        p, C = curve_fit(g, (xx, yy), cut.ravel(), p0=[cut[m - 3:m + 4, m - 3:m + 4].max(), 0, 0, 0])
        res = cut.ravel() - g((xx, yy), *p)
        C = C * np.var(res) / max(np.var(res), 1e-30)
        dE, dN = -p[1] * GRID, p[2] * GRID                    # east is to the left in the stamp
        eE, eN = math.sqrt(C[1, 1]) * GRID, math.sqrt(C[2, 2]) * GRID
        tmean = float(np.mean([e["tm"] for e in E]))
        u = tr.clones(np.array([tmean]), 1)[0, 0]
        ra_m = float(np.degrees(np.arctan2(u[1], u[0])) % 360)
        de_m = float(np.degrees(np.arcsin(u[2])))
        out["astrometry"] = dict(mjd_utc=tmean, offset_E_arcsec=float(dE), offset_N_arcsec=float(dN), err_E_fit=float(eE), err_N_fit=float(eN),
                                 ra=ra_m + dE / 3600 / math.cos(math.radians(de_m)), dec=de_m + dN / 3600, ra_pred=ra_m, dec_pred=de_m,
                                 peak=float(p[0]), ast_rms_mean=float(np.mean([e["ast_rms"] for e in E])))
    except Exception as ex:
        out["astrometry"] = dict(error=str(ex))
    # blind scan: the clones of an orbit fitted WITHOUT the 2014-2018 DECam points (2025-2026 data only), each
    # giving its own place in every exposure; combined fixed-variant S/N per clone vs its along-track offset
    import os
    if os.environ.get("BLIND_TRACK"):
        tb = NTrack(os.environ["BLIND_TRACK"], stn="309")
        sig = np.load(prefix + "_null.npz")["sig"]
        wgt = 1 / sig ** 2
        tm = np.array([e["tm"] for e in E])
        U = tb.clones(tm, 300)                                  # (301, m, 3)
        RA = np.degrees(np.arctan2(U[..., 1], U[..., 0])) % 360
        DE = np.degrees(np.arcsin(U[..., 2]))
        # along-track unit vector: the 2025-only clone cloud's major axis at the first exposure
        e_ = (RA[:, 0] - E[0]["ra"][1]) * math.cos(math.radians(E[0]["dec"][1])) * 3600
        n_ = (DE[:, 0] - E[0]["dec"][1]) * 3600
        C2 = np.cov(np.stack([e_, n_]))
        ev, evec = np.linalg.eigh(C2)
        ax = evec[:, 1]
        scan = []
        perp = np.array([-ax[1], ax[0]])
        for al in np.arange(-90, 90.01, 0.2):              # a grid over the 2025-only region: +-3 sigma along,
            for ac in np.arange(-2.0, 2.01, 0.25):          # +-2" across (sigma_minor ~1"); same offset in all exposures
                dE, dN = al * ax + ac * perp
                Fk = []
                for j, e in enumerate(E):
                    a_ = e["ra"][1] + dE / 3600 / math.cos(math.radians(e["dec"][1]))
                    d_ = e["dec"][1] + dN / 3600
                    x, y = (float(v) for v in e["w"].all_world2pix(a_, d_, 0))
                    sc = 10 ** (0.4 * (e["zp"] - 25.0))
                    Fk.append(fit(e["img"], x, y, e["rel"], e["fwhm"], e["src"], e["pix"], band, fixed=True) / sc)
                Fk = np.array(Fk)
                if not np.isfinite(Fk).all():
                    continue
                fc = float(np.sum(wgt * Fk) / wgt.sum())
                scan.append(dict(along=float(al), across=float(ac), dE=float(dE), dN=float(dN),
                                 snr=float(fc / out["combined"]["fixed"]["sigma"])))
        best = max(scan, key=lambda s: s["snr"])
        # where the 2025-only clones put the object relative to the full-fit prediction (in sigma along the axis)
        al_cl = e_ * ax[0] + n_ * ax[1]
        out["blind_scan"] = dict(track=os.environ["BLIND_TRACK"], n_points=len(scan),
                                 clone_along_mean=float(al_cl.mean()), clone_along_std=float(al_cl.std()), sigma_major=float(math.sqrt(ev[1])),
                                 sigma_minor=float(math.sqrt(ev[0])), best=best,
                                 n_above_4=int(sum(s["snr"] > 4 for s in scan)), points=scan)
        print("blind scan best:", best, "sigma_major", math.sqrt(ev[1]))
    Path(prefix + ".json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("V_pred", "mag_pred", "combined", "astrometry")}, indent=1))


if __name__ == "__main__":
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    main(*sys.argv[1:])
