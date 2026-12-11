"""Local astrometry against Gaia DR3 (proper motions to the epoch) and PSF-fit centroids."""
import io, json, math, os, time
import numpy as np
import requests
from scipy.optimize import curve_fit

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gaia_cache")
os.makedirs(CACHE, exist_ok=True)


def gaia_cone(ra, dec, r_deg, gmax=20.5):
    key = os.path.join(CACHE, f"g_{ra:.4f}_{dec:.4f}_{r_deg:.3f}.json")
    if os.path.exists(key):
        return json.load(open(key))
    q = (f"SELECT source_id, ra, dec, pmra, pmdec, parallax, ra_error, dec_error, phot_g_mean_mag, bp_rp, ruwe "
         f"FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {r_deg})) "
         f"AND phot_g_mean_mag < {gmax}")
    for k in range(4):
        try:
            r = requests.post(GAIA_TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="json", QUERY=q), timeout=300)
            r.raise_for_status()
            j = r.json()
            break
        except Exception as e:  # noqa
            time.sleep(10 * (k + 1))
    cols = [c["name"] for c in j["metadata"]]
    rows = [dict(zip(cols, x)) for x in j["data"]]
    json.dump(rows, open(key, "w"))
    return rows


def gaia_at_epoch(rows, jyear):
    """Positions at epoch (linear proper motion from J2016.0; parallax ignored, < 1 mas typical)."""
    dt = jyear - 2016.0
    out = []
    for s in rows:
        pmra = s["pmra"] or 0.0
        pmdec = s["pmdec"] or 0.0
        dec = s["dec"] + pmdec * dt / 3.6e6
        ra = s["ra"] + pmra * dt / 3.6e6 / math.cos(math.radians(s["dec"]))
        out.append((ra, dec, s["phot_g_mean_mag"], s["ruwe"] or 1.0, s["pmra"] is not None))
    return np.array(out, float)


def gauss2d(xy, amp, x0, y0, s, bg):
    x, y = xy
    return (amp * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / (2 * s * s)) + bg).ravel()


def centroid(img, x, y, n=6, sfix=None, noise=None):
    """Gaussian PSF fit in a (2n+1)^2 box around (x, y). Returns x, y, sx_err, sy_err, flux, snr, sigma.
    noise: per-pixel sigma (scalar); if given, errors come from it, else from the fit residuals."""
    x0, y0 = int(round(x)), int(round(y))
    if x0 - n < 0 or y0 - n < 0 or x0 + n + 1 > img.shape[1] or y0 + n + 1 > img.shape[0]:
        return None
    box = img[y0 - n:y0 + n + 1, x0 - n:x0 + n + 1].astype(float)
    if not np.all(np.isfinite(box)):
        return None
    yy, xx = np.mgrid[y0 - n:y0 + n + 1, x0 - n:x0 + n + 1]
    bg = np.median(np.r_[box[0], box[-1], box[:, 0], box[:, -1]])
    s0 = sfix if sfix else 1.5
    try:
        if sfix:
            f = lambda xy, amp, xc, yc, b: gauss2d(xy, amp, xc, yc, sfix, b)
            p, c = curve_fit(f, (xx, yy), box.ravel(), p0=[max(box.max() - bg, 1e-3), x, y, bg],
                             sigma=None if noise is None else np.full(box.size, noise), absolute_sigma=noise is not None,
                             maxfev=5000)
            amp, xc, yc, b = p; s = sfix
            ex, ey = math.sqrt(abs(c[1, 1])), math.sqrt(abs(c[2, 2])); ea = math.sqrt(abs(c[0, 0]))
        else:
            p, c = curve_fit(gauss2d, (xx, yy), box.ravel(), p0=[max(box.max() - bg, 1e-3), x, y, s0, bg],
                             sigma=None if noise is None else np.full(box.size, noise), absolute_sigma=noise is not None,
                             maxfev=5000)
            amp, xc, yc, s, b = p
            ex, ey = math.sqrt(abs(c[1, 1])), math.sqrt(abs(c[2, 2])); ea = math.sqrt(abs(c[0, 0]))
    except Exception:  # noqa
        return None
    if not (abs(xc - x) < n and abs(yc - y) < n and 0.4 < abs(s) < 6):
        return None
    flux = 2 * math.pi * amp * s * s
    return dict(x=xc, y=yc, ex=ex, ey=ey, flux=flux, snr=amp / ea if ea > 0 else 0, sigma=abs(s), bg=b)


def tan_proj(ra, dec, ra0, dec0):
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    cd = np.sin(dec) * np.sin(dec0) + np.cos(dec) * np.cos(dec0) * np.cos(ra - ra0)
    xi = np.cos(dec) * np.sin(ra - ra0) / cd
    eta = (np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)) / cd
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def tan_deproj(xi, eta, ra0, dec0):
    xi, eta = np.radians(np.asarray(xi) / 3600), np.radians(np.asarray(eta) / 3600)
    r0, d0 = math.radians(ra0), math.radians(dec0)
    den = math.cos(d0) - eta * math.sin(d0)
    ra = r0 + np.arctan2(xi, den)
    dec = np.arctan2(math.sin(d0) + eta * math.cos(d0), np.hypot(xi, den))
    return np.degrees(ra) % 360, np.degrees(dec)


def local_solution(img, wcs, stars, ra0, dec0, sigma_psf, noise, gmin=14.5, gmax=20.0, rmax_arcsec=200, order=1):
    """Centroid Gaia stars near (ra0, dec0) and fit pixel -> tangent plane (linear, 6 params; order=2 adds quadratic).
    Returns a function pix->(ra,dec), its rms (arcsec) and the star table."""
    xi_s, eta_s = tan_proj(stars[:, 0], stars[:, 1], ra0, dec0)
    sel = (stars[:, 2] > gmin) & (stars[:, 2] < gmax) & (np.hypot(xi_s, eta_s) < rmax_arcsec) & (stars[:, 3] < 1.4)
    px, py = wcs.all_world2pix(stars[sel, 0], stars[sel, 1], 0)
    meas = []
    for k, (x, y) in enumerate(zip(px, py)):
        c = centroid(img, x, y, n=max(4, int(3 * sigma_psf)), noise=noise)
        if c is None or c["snr"] < 15 or abs(c["sigma"] - sigma_psf) > 0.5 * sigma_psf:
            continue
        meas.append((c["x"], c["y"], xi_s[sel][k], eta_s[sel][k], c["ex"], c["ey"]))
    m = np.array(meas)
    if len(m) < 6:
        raise RuntimeError(f"only {len(m)} reference stars")

    def design(x, y):
        x = x - m0[0]; y = y - m0[1]
        cols = [np.ones_like(x), x, y] + ([x * x, x * y, y * y] if order == 2 else [])
        return np.stack(cols, -1)

    m0 = m[:, :2].mean(0)
    keep = np.ones(len(m), bool)
    for _ in range(4):
        A = design(m[keep, 0], m[keep, 1])
        cx, *_ = np.linalg.lstsq(A, m[keep, 2], rcond=None)
        cy, *_ = np.linalg.lstsq(A, m[keep, 3], rcond=None)
        A_all = design(m[:, 0], m[:, 1])
        rx, ry = m[:, 2] - A_all @ cx, m[:, 3] - A_all @ cy
        rr = np.hypot(rx, ry)
        rms = math.sqrt(np.mean(rr[keep] ** 2) / 2)
        keep = rr < max(3 * rms * math.sqrt(2), 0.05)
    A = design(m[keep, 0], m[keep, 1])
    npar = A.shape[1]
    rms1 = math.sqrt((np.sum(rx[keep] ** 2) + np.sum(ry[keep] ** 2)) / (2 * (keep.sum() - npar)))
    cov = np.linalg.inv(A.T @ A) * rms1 ** 2

    def to_sky(x, y):
        a = design(np.atleast_1d(x), np.atleast_1d(y))
        xi, eta = a @ cx, a @ cy
        e_sol = math.sqrt(float(a[0] @ cov @ a[0]))   # solution error at that pixel (per axis)
        r, d = tan_deproj(xi, eta, ra0, dec0)
        return float(r[0]), float(d[0]), e_sol
    scale = math.sqrt(abs(cx[1] * cy[2] - cx[2] * cy[1]))
    return to_sky, dict(n_ref=int(keep.sum()), rms=rms1, scale=scale)
