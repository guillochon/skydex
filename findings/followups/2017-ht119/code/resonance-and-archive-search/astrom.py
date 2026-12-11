"""Local astrometry and photometry on a CCD stamp against Gaia DR3 (proper motions taken to the epoch).

calibrate(img, pix2sky, ra0, dec0, epoch_jyear, ...) -> affine solution pixel -> tangent plane at (ra0, dec0)
measure(img, sol, ra_pred, dec_pred, fwhm, ...) -> forced/free PSF fit of the target and its position.
"""
import csv, io, json, math, os, urllib.parse, urllib.request, hashlib
from pathlib import Path
import numpy as np
from scipy import ndimage, optimize

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
UA = {"User-Agent": "skydex-precovery"}
CACHE = Path(os.environ.get("GAIA_CACHE", "."))


def gaia(ra, dec, radius_deg):
    q = ("SELECT source_id, ra, dec, pmra, pmdec, parallax, ra_error, dec_error, pmra_error, pmdec_error, "
         "phot_g_mean_mag, bp_rp FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
         f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_deg:.5f})) AND phot_g_mean_mag < 20.5")
    key = CACHE / ("gaia_" + hashlib.sha1(q.encode()).hexdigest()[:12] + ".csv")
    if key.exists():
        body = key.read_text()
    else:
        data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
        with urllib.request.urlopen(urllib.request.Request(GAIA_TAP, data=data, headers=UA), timeout=600) as r:
            body = r.read().decode()
        key.write_text(body)
    rows = list(csv.DictReader(io.StringIO(body)))
    f = lambda r, k: float(r[k]) if r[k] not in ("", None) else np.nan
    return {k: np.array([f(r, k) for r in rows]) for k in ("ra", "dec", "pmra", "pmdec", "ra_error", "dec_error",
                                                             "pmra_error", "pmdec_error", "phot_g_mean_mag", "bp_rp")}


def gaia_at(g, epoch_jyear):
    dt = epoch_jyear - 2016.0
    pmra = np.nan_to_num(g["pmra"])
    pmdec = np.nan_to_num(g["pmdec"])
    ra = g["ra"] + pmra * dt / 3.6e6 / np.cos(np.radians(g["dec"]))
    dec = g["dec"] + pmdec * dt / 3.6e6
    err = np.hypot(np.nan_to_num(g["ra_error"], nan=1.0), np.hypot(np.nan_to_num(g["pmra_error"], nan=3.0) * dt,
                                                                   0)) / 1000      # arcsec, rough
    return ra, dec, err


def tangent(ra, dec, ra0, dec0):
    a, d = np.radians(ra - ra0), np.radians(dec)
    d0 = math.radians(dec0)
    c = math.sin(d0) * np.sin(d) + math.cos(d0) * np.cos(d) * np.cos(a)
    xi = np.cos(d) * np.sin(a) / c
    eta = (math.cos(d0) * np.sin(d) - math.sin(d0) * np.cos(d) * np.cos(a)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def untangent(xi, eta, ra0, dec0):
    xi, eta = np.radians(np.asarray(xi) / 3600), np.radians(np.asarray(eta) / 3600)
    a0, d0 = math.radians(ra0), math.radians(dec0)
    den = math.cos(d0) - eta * math.sin(d0)
    ra = a0 + np.arctan2(xi, den)
    dec = np.arctan2(math.sin(d0) + eta * math.cos(d0), np.hypot(xi, den))
    return np.degrees(ra) % 360, np.degrees(dec)


def robust_sigma(x):
    x = x[np.isfinite(x)]
    return 1.4826 * float(np.median(np.abs(x - np.median(x))))


def gauss(p, x, y):
    a, x0, y0, s, b = p
    return a * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / (2 * s * s)) + b


def fit_psf(img, x, y, half, sigma_pix=None, noise=None, fix_xy=False):
    """Circular Gaussian fit in a box; returns dict with x, y, flux, errors (from the covariance)."""
    xi, yi = int(round(x)), int(round(y))
    if not (half <= xi < img.shape[1] - half and half <= yi < img.shape[0] - half):
        return None
    box = img[yi - half:yi + half + 1, xi - half:xi + half + 1]
    if not np.all(np.isfinite(box)):
        return None
    yy, xx = np.mgrid[yi - half:yi + half + 1, xi - half:xi + half + 1]
    bg0 = float(np.median(np.r_[box[0], box[-1], box[:, 0], box[:, -1]]))
    s0 = sigma_pix or 1.2
    if fix_xy:
        def res(p):
            return (gauss((p[0], x, y, s0, p[1]), xx, yy) - box).ravel()
        r = optimize.least_squares(res, [max(box.max() - bg0, 1), bg0])
        a, b = r.x
        x0, y0, s = x, y, s0
    elif sigma_pix:
        def res(p):
            return (gauss((p[0], p[1], p[2], s0, p[3]), xx, yy) - box).ravel()
        r = optimize.least_squares(res, [max(box[half, half] - bg0, 1), x, y, bg0])
        a, x0, y0, b = r.x
        s = s0
    else:
        def res(p):
            return (gauss(p, xx, yy) - box).ravel()
        r = optimize.least_squares(res, [max(box.max() - bg0, 1), x, y, s0, bg0])
        a, x0, y0, s, b = r.x
    J = r.jac
    nz = noise if noise is not None else robust_sigma(box - gauss((a, x0, y0, s, b), xx, yy))
    try:
        cov = np.linalg.inv(J.T @ J) * nz * nz
    except np.linalg.LinAlgError:
        return None
    if np.any(np.diag(cov) < 0) or not np.all(np.isfinite(cov)):
        return None
    flux = 2 * math.pi * a * s * s
    out = dict(x=float(x0), y=float(y0), amp=float(a), sigma=float(abs(s)), bg=float(b), flux=float(flux))
    out["amp_err"] = float(math.sqrt(cov[0, 0]))
    if not fix_xy:
        out["x_err"], out["y_err"] = float(math.sqrt(cov[1, 1])), float(math.sqrt(cov[2, 2]))
    # S/N of a PSF-weighted flux for a known-shape Gaussian: amp / amp_err
    out["snr"] = float(a / out["amp_err"]) if out["amp_err"] > 0 else 0.0
    return out


def detect(img, nsig=8.0, fwhm=3.0, border=12, max_peak=None):
    s = robust_sigma(img)
    bg = np.median(img[np.isfinite(img)])
    sm = ndimage.gaussian_filter(np.nan_to_num(img - bg), fwhm / 2.355)
    pk = (sm == ndimage.maximum_filter(sm, 7)) & (sm > nsig * s / (2 * math.sqrt(math.pi) * fwhm / 2.355))
    ys, xs = np.nonzero(pk)
    keep = (xs >= border) & (xs < img.shape[1] - border) & (ys >= border) & (ys < img.shape[0] - border)
    if max_peak is not None:
        keep &= img[ys, xs] < max_peak
    return xs[keep], ys[keep], s


def calibrate(img, pix2sky, ra0, dec0, epoch_jyear, fwhm_guess=3.0, radius_pix=None, max_peak=None,
              order=1, gaia_radius_deg=0.08, rot_search=0):
    """Detect stars, match to Gaia DR3 at the epoch, fit pixel -> (xi, eta) about (ra0, dec0).
    pix2sky(x, y) -> (ra, dec) approximate. Returns solution dict."""
    xs, ys, s = detect(img, fwhm=fwhm_guess, max_peak=max_peak)
    if radius_pix is not None:
        cx, cy = img.shape[1] / 2, img.shape[0] / 2
    st = []
    for x, y in zip(xs, ys):
        f = fit_psf(img, x, y, 5)
        if f and 0.5 < f["sigma"] < 4 * fwhm_guess / 2.355 and f.get("x_err", 9) < 0.3 and abs(f["x"] - x) < 2:
            st.append(f)
    if len(st) < 8:
        raise RuntimeError(f"only {len(st)} stars")
    sx = np.array([f["x"] for f in st])
    sy = np.array([f["y"] for f in st])
    sig_psf = float(np.median([f["sigma"] for f in st]))
    g = gaia(ra0, dec0, gaia_radius_deg)
    gra, gdec, gerr = gaia_at(g, epoch_jyear)
    gxi, geta = tangent(gra, gdec, ra0, dec0)
    ra, dec = pix2sky(sx, sy)
    xi, eta = tangent(np.asarray(ra), np.asarray(dec), ra0, dec0)
    # global offset by voting
    from scipy.spatial import cKDTree
    tree = cKDTree(np.c_[gxi, geta])
    if rot_search:
        # coarse rotation + offset search on the brightest detections and Gaia G < 18 (approximate WCS
        # without its distortion terms can be rotated by a degree or two and offset by ~1')
        o = np.argsort([-f["amp"] for f in st])[:150]
        bg_ = g["phot_g_mean_mag"] < 18
        best = (0, 0.0, 0.0, 0.0)
        for ang in np.arange(-rot_search, rot_search + 1e-9, 0.25):
            c, sn = math.cos(math.radians(ang)), math.sin(math.radians(ang))
            X = c * xi[o] - sn * eta[o]
            Y = sn * xi[o] + c * eta[o]
            dx = (gxi[bg_][None, :] - X[:, None]).ravel()
            dy = (geta[bg_][None, :] - Y[:, None]).ravel()
            m = (abs(dx) < 240) & (abs(dy) < 240)
            H, xe, ye = np.histogram2d(dx[m], dy[m], bins=240, range=[[-240, 240], [-240, 240]])
            i, j = np.unravel_index(H.argmax(), H.shape)
            if H.max() > best[0]:
                best = (H.max(), ang, xe[i] + 1, ye[j] + 1)
        c, sn = math.cos(math.radians(best[1])), math.sin(math.radians(best[1]))
        xi, eta = c * xi - sn * eta + best[2], sn * xi + c * eta + best[3]
    best, off = 0, (0.0, 0.0)
    for r in (20.0, 6.0, 2.0):
        d, j = tree.query(np.c_[xi + off[0], eta + off[1]], distance_upper_bound=r)
        ok = np.isfinite(d)
        if ok.sum() >= 5:
            off = (off[0] + float(np.median(gxi[j[ok]] - (xi[ok] + off[0]))),
                   off[1] + float(np.median(geta[j[ok]] - (eta[ok] + off[1]))))
    CX, CY = float(np.median(sx)), float(np.median(sy))

    def design(x, y):
        x, y = (np.asarray(x, float) - CX) / 1000, (np.asarray(y, float) - CY) / 1000
        cols = [np.ones_like(x), x, y]
        if order >= 2:
            cols += [x * x, x * y, y * y]
        if order >= 3:
            cols += [x ** 3, x * x * y, x * y * y, y ** 3]
        return np.vstack(cols).T

    def lin(x, y):
        x, y = (np.asarray(x, float) - CX) / 1000, (np.asarray(y, float) - CY) / 1000
        return np.vstack([np.ones_like(x), x, y]).T
    # start: approximate WCS + voted offset, as an affine model; then match and refit with shrinking radius
    A0 = lin(sx, sy)
    cxi = np.linalg.lstsq(A0, xi + off[0], rcond=None)[0]
    ceta = np.linalg.lstsq(A0, eta + off[1], rcond=None)[0]
    for r, dsn in ((4.0, lin), (2.0, lin), (1.0, design), (0.7, design)):
        A = dsn(sx, sy) if dsn is design else A0
        if len(cxi) != A.shape[1]:
            A = A0
        pxi, peta = A @ cxi, A @ ceta
        d, j = tree.query(np.c_[pxi, peta], distance_upper_bound=r)
        ok = np.isfinite(d)
        d2, _ = tree.query(np.c_[gxi[j[ok]], geta[j[ok]]], k=2)
        good = np.where(ok)[0][d2[:, 1] > 2.0]
        X, Y, GX, GE = sx[good], sy[good], gxi[j[good]], geta[j[good]]
        Ad = dsn(X, Y)
        cxi = np.linalg.lstsq(Ad, GX, rcond=None)[0]
        ceta = np.linalg.lstsq(Ad, GE, rcond=None)[0]
    use = np.ones(len(X), bool)
    for _ in range(8):
        A = design(X[use], Y[use])
        cxi, *_ = np.linalg.lstsq(A, GX[use], rcond=None)
        ceta, *_ = np.linalg.lstsq(A, GE[use], rcond=None)
        A_all = design(X, Y)
        rx, ry = GX - A_all @ cxi, GE - A_all @ ceta
        rr = np.hypot(rx, ry)
        lim = max(3 * 1.4826 * np.median(rr[use]), 0.05)
        new = rr < lim
        if np.array_equal(new, use):
            break
        use = new
    A = design(X[use], Y[use])
    rms_x, rms_y = float(np.std(rx[use])), float(np.std(ry[use]))
    covA = np.linalg.inv(A.T @ A)
    return dict(cxi=cxi, ceta=ceta, design=design, ra0=ra0, dec0=dec0, n=int(use.sum()), rms_xi=rms_x,
                rms_eta=rms_y, covA=covA, sig_psf=sig_psf, sky_sigma=s, n_det=len(st), n_match=len(good))


def pix_to_sky(sol, x, y):
    a = sol["design"](np.atleast_1d(float(x)), np.atleast_1d(float(y)))
    xi, eta = (a @ sol["cxi"]).item(), (a @ sol["ceta"]).item()
    ra, dec = untangent(xi, eta, sol["ra0"], sol["dec0"])
    # transform error at this point: model rms times leverage
    lev = (a @ sol["covA"] @ a.T).item()
    return float(ra), float(dec), math.sqrt(lev) * sol["rms_xi"], math.sqrt(lev) * sol["rms_eta"], a


def sky_to_pix(sol, ra, dec, x_guess, y_guess):
    xi, eta = tangent(np.atleast_1d(ra), np.atleast_1d(dec), sol["ra0"], sol["dec0"])
    x, y = x_guess, y_guess
    for _ in range(10):
        a = sol["design"](np.atleast_1d(x), np.atleast_1d(y))
        fx, fy = (a @ sol["cxi"]).item(), (a @ sol["ceta"]).item()
        h = 0.5
        ax = sol["design"](np.atleast_1d(x + h), np.atleast_1d(y))
        ay = sol["design"](np.atleast_1d(x), np.atleast_1d(y + h))
        J = np.array([[((ax @ sol["cxi"]).item() - fx) / h, ((ay @ sol["cxi"]).item() - fx) / h],
                      [((ax @ sol["ceta"]).item() - fy) / h, ((ay @ sol["ceta"]).item() - fy) / h]])
        d = np.linalg.solve(J, [float(xi[0]) - fx, float(eta[0]) - fy])
        x, y = x + d[0], y + d[1]
    return float(x), float(y), J
