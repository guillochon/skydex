"""Forced scene-modelled photometry of ELS25A on CFHT MegaCam Elixir frames (2006-2007), with a Gaia-refined WCS.

Per frame (the CCD holding the prediction, fetched by cfht_fetch.py):
 1. Times: MJD-OBS (start) and EXPTIME; the predicted place (N-body clones, observer Mauna Kea) at start and end.
 2. Astrometry: Gaia DR3 stars (G 16-20.5) within 2.5' of the prediction, proper motion to the epoch, centroided on
    the frame (2-D Gaussian); the median offset (frame WCS minus Gaia) is removed; its scatter / sqrt(N) and the
    rms are recorded. The PSF FWHM is the median of the star fits.
 3. Photometry: scene.fit (Legacy Surveys DR10 static sources + background + trailed mover), free and fixed variants,
    zero point from the same fit on isolated LS PSF stars, empirical null from 1500 random places on a 900x900 stamp.
python cfht_forced.py TRACK.npz OUT.json frames...
"""
import json, math, sys
from pathlib import Path
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import curve_fit
sys.path.insert(0, str(Path(__file__).resolve().parent))
from els_track import NTrack
from forced import ls_cat
from scene import fit

COL = {"g": 0.36, "r": -0.23, "i": -0.50, "z": -0.71}
rng = np.random.default_rng(23)
HALF = 450


def gaia(ra, dec, r_deg, epoch_jyear):
    q = (f"SELECT ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE "
         f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {r_deg}))=1 AND phot_g_mean_mag BETWEEN 16 AND 20.5")
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="json", QUERY=q), timeout=600)
    j = r.json()
    cols = [c["name"] for c in j["metadata"]]
    out = []
    for row in j["data"]:
        d = dict(zip(cols, row))
        dt = epoch_jyear - 2016.0
        pmra, pmdec = d["pmra"] or 0.0, d["pmdec"] or 0.0
        out.append((d["ra"] + pmra * dt / 3.6e6 / math.cos(math.radians(d["dec"])), d["dec"] + pmdec * dt / 3.6e6, d["phot_g_mean_mag"]))
    return out


def g2(xy, a, x0, y0, s, b):
    x, y = xy
    return (a * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / (2 * s * s)) + b).ravel()


def centroid(img, x, y, n=7):
    xi, yi = int(round(x)), int(round(y))
    st = img[yi - n:yi + n + 1, xi - n:xi + n + 1]
    if st.shape != (2 * n + 1, 2 * n + 1) or not np.isfinite(st).all():
        return None
    yy, xx = np.mgrid[yi - n:yi + n + 1, xi - n:xi + n + 1]
    try:
        p, _ = curve_fit(g2, (xx, yy), st.ravel(), p0=[st.max() - np.median(st), x, y, 1.8, np.median(st)], maxfev=4000)
    except Exception:
        return None
    if not (0.6 < abs(p[3]) < 6 and abs(p[1] - x) < 4 and abs(p[2] - y) < 4 and p[0] > 0):
        return None
    return p[1], p[2], 2.3548 * abs(p[3])


def one(path, tr):
    hd = fits.open(path)
    P, h = hd[0].header, hd[1].header
    img = hd[1].data.astype(float)
    w = WCS(h)
    K = lambda k: h[k] if k in h else P[k]
    band = K("FILTER")[0]
    t0 = K("MJD-OBS")
    exp = K("EXPTIME")
    u = tr.clones(np.array([t0, t0 + exp / 2 / 86400, t0 + exp / 86400]), 300)
    ra = np.degrees(np.arctan2(u[..., 1], u[..., 0])) % 360
    dec = np.degrees(np.arcsin(u[..., 2]))
    V = float(tr.vmag(t0 + exp / 2 / 86400)[0])
    # astrometric refinement with Gaia DR3: a coarse shift by voting over peak-star pairs, then Gaussian centroids
    jy = 2000.0 + (t0 + exp / 2 / 86400 - 51544.5) / 365.25
    cra, cde = (float(v) for v in w.all_pix2world(img.shape[1] / 2, img.shape[0] / 2, 0))
    G = gaia(cra, cde, 8.5 / 60, jy)
    from scipy import ndimage
    sm = ndimage.gaussian_filter(np.nan_to_num(img), 1.5)
    bgm, bgs = np.median(sm), 1.4826 * np.median(np.abs(sm - np.median(sm)))
    pk = (sm == ndimage.maximum_filter(sm, 9)) & (sm > bgm + 15 * bgs)
    py, px = np.nonzero(pk)
    gxy = np.array([[float(v) for v in w.all_world2pix(a, d, 0)] for a, d, _ in G])
    votes = []
    for gx, gy in gxy:
        m = (np.abs(px - gx) < 40) & (np.abs(py - gy) < 40)
        votes += list(zip(px[m] - gx, py[m] - gy))
    V2 = np.array(votes)
    Hh, xe, ye = np.histogram2d(V2[:, 0], V2[:, 1], bins=80, range=[[-40, 40], [-40, 40]])
    Hh = ndimage.uniform_filter(Hh, 3)
    best = None
    for flat in np.argsort(Hh.ravel())[::-1][:6]:          # try the strongest vote peaks; keep the one matching most stars
        i, j = np.unravel_index(flat, Hh.shape)
        sx, sy = (xe[i] + xe[i + 1]) / 2, (ye[j] + ye[j + 1]) / 2
        o_, f_, p_ = [], [], []
        for (gx, gy), (a, d, gm) in zip(gxy, G):
            c = centroid(img, gx + sx, gy + sy)
            if c and abs(c[0] - gx - sx) < 2.5 and abs(c[1] - gy - sy) < 2.5:
                o_.append((c[0] - gx, c[1] - gy))
                f_.append(c[2])
                p_.append((gx, gy))
        if best is None or len(o_) > len(best[0]):
            best = (o_, f_, p_)
    offs, fw, pos = best
    offs, pos = np.array(offs), np.array(pos)
    n_all = len(offs)
    xp, yp = (float(v) for v in w.all_world2pix(ra[0, 1], dec[0, 1], 0))
    near = np.hypot(pos[:, 0] - xp, pos[:, 1] - yp) < 1000         # stars within ~3' of the prediction
    if near.sum() < 5:
        near = np.argsort(np.hypot(pos[:, 0] - xp, pos[:, 1] - yp))[:8]
    dx, dy = np.median(offs[near], 0)
    rms = float(np.sqrt(np.mean(np.sum((offs[near] - [dx, dy]) ** 2, 1)) / 2))
    offs = offs[near]
    pix = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))) * 3600
    fwhm = float(np.median(fw))
    def topix(a, d):
        x, y = w.all_world2pix(a, d, 0)
        return float(x) + dx, float(y) + dy
    cx, cy = topix(ra[0, 1], dec[0, 1])
    (xs, ys), (xe, ye) = topix(ra[0, 0], dec[0, 0]), topix(ra[0, 2], dec[0, 2])
    rel = [((xs - cx, ys - cy), (xe - cx, ye - cy))]
    st, x0, y0 = img, 0, 0
    cx_s, cy_s = cx, cy
    res = dict(file=Path(path).name, band=band, mjd_start=t0, exptime=exp, mjd_mid=t0 + exp / 2 / 86400, V_pred=V,
               mag_pred=V + COL[band], ra=float(ra[0, 1]), dec=float(dec[0, 1]), x=cx, y=cy,
               n_gaia=len(offs), n_gaia_ccd=n_all, wcs_shift_pix=[float(dx), float(dy)], wcs_rms_arcsec=rms * pix,
               wcs_shift_err_arcsec=rms * pix / math.sqrt(max(len(offs), 1)), fwhm_arcsec=fwhm * pix, pix_arcsec=pix,
               trail_arcsec=math.hypot(xe - xs, ye - ys) * pix)
    if band == "z":
        res["skipped"] = "z: predicted S/N too low"
        print(json.dumps(res))
        return res
    cat = ls_cat(cra, cde, 7.5 / 60 / 1.42)
    src = []
    for c in cat:
        x, y = (float(v) for v in w.all_world2pix(c["ra"], c["dec"], 0))
        f = c["flux"].get(band, 0)
        src.append(dict(x=x + dx - x0, y=y + dy - y0, type=c["type"], r_half=c.get("shape_r", 0.0), F_cat=max(f, 0),
                        mag=22.5 - 2.5 * math.log10(f) if f > 0 else 99))
    xy = np.array([[s["x"], s["y"]] for s in src])
    zps = []
    for i, s in enumerate(src):
        if s["type"] == "PSF" and 17.5 < s["mag"] < 22.5:
            if np.sort(np.hypot(xy[:, 0] - s["x"], xy[:, 1] - s["y"]))[1] * pix < 4:
                continue
            F = fit(st, s["x"], s["y"], None, fwhm, [o for j, o in enumerate(src) if j != i], pix, band)
            if np.isfinite(F) and F > 0:
                zps.append(s["mag"] + 2.5 * math.log10(F))
    zp = float(np.median(zps))
    for s in src:     # catalogue flux -> frame counts, for the fixed variant
        s["F_cat"] = 10 ** (-0.4 * (s["mag"] - zp)) if s["mag"] < 90 else 0.0
    res.update(zp=zp, n_zp=len(zps), zp_spread=float(1.4826 * np.median(np.abs(np.array(zps) - zp))),
               zp_elixir=float(K("PHOT_C") + 2.5 * math.log10(exp)))
    for variant in ("free", "fixed"):
        F = fit(st, cx_s, cy_s, rel, fwhm, src, pix, band, fixed=(variant == "fixed"))
        nulls = []
        while len(nulls) < 1500:
            x, y = rng.uniform(60, st.shape[1] - 60), rng.uniform(60, st.shape[0] - 60)
            v = fit(st, x, y, rel, fwhm, src, pix, band, fixed=(variant == "fixed"))
            if np.isfinite(v):
                nulls.append(v)
        nulls = np.array(nulls)
        sig = 1.4826 * np.median(np.abs(nulls - np.median(nulls)))
        Fp = 10 ** (-0.4 * (res["mag_pred"] - zp))
        res[variant] = dict(flux=F, sigma=float(sig), snr=float((F - np.median(nulls)) / sig), p_null=float(np.mean(nulls >= F)),
                            snr_expected=float(Fp / sig), mag=float(zp - 2.5 * math.log10(F)) if F > 0 else None,
                            lim5=float(zp - 2.5 * math.log10(5 * sig)))
    print(json.dumps(res))
    return res


if __name__ == "__main__":
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    tr = NTrack(sys.argv[1], stn="568")
    out = [one(p, tr) for p in sys.argv[3:]]
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
