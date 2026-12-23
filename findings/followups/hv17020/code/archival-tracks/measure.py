"""Matched-filter measurement at the prediction on single CCDs or cutouts (HSC CORR, CFHT Elixir cutouts, DECam InstCal).

prep(path, kind, ...) -> dict with background-subtracted image, WCS tied to Gaia DR3, Moffat PSF from Gaia stars, and
flux / noise maps in units of the PSF flux (zero point from Gaia-selected Pan-STARRS1 stars). The noise is rescaled so that the
S/N map of source-free sky has unit robust scatter.
"""
import csv, io, json, math, os, warnings
import numpy as np, requests, sep
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates, binary_dilation
warnings.simplefilter("ignore")
CACHE = os.path.expanduser("~/hv17020/cat"); os.makedirs(CACHE, exist_ok=True)


def _get(url, params):
    import time
    for k in range(5):
        try:
            r = requests.get(url, params=params, timeout=90, headers={"User-Agent": "precovery-script"}); r.raise_for_status(); return r.text
        except Exception as e:
            err = e; time.sleep(3 * (k + 1))
    raise err


def catalogs(ra, dec, mjd, rad=0.06):
    """Gaia DR3 (proper motion applied to mjd) with PS1 DR1 mean PSF magnitudes, from the ESA Gaia archive (0.01 deg cache grid)."""
    ra, dec = round(ra / .01) * .01, round(dec / .01) * .01
    box = f"ra BETWEEN {ra - rad:.4f} AND {ra + rad:.4f} AND dec BETWEEN {dec - rad:.4f} AND {dec + rad:.4f}"
    out = []
    for tag, q in (("gaia", "SELECT ra, dec, pmra, pmdec, phot_g_mean_mag AS gmag FROM gaiadr3.gaia_source WHERE " + box),
                   ("ps1", "SELECT ra, dec, g_mean_psf_mag AS g, r_mean_psf_mag AS r, i_mean_psf_mag AS i, z_mean_psf_mag AS z FROM gaiadr2.panstarrs1_original_valid WHERE r_mean_psf_mag < 21.5 AND " + box)):
        f = f"{CACHE}/{tag}_{ra:.2f}_{dec:.2f}.csv"
        if not os.path.exists(f):
            t = _get("https://gea.esac.esa.int/tap-server/tap/sync", dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
            tmp = f + f".{os.getpid()}"; open(tmp, "w").write(t); os.replace(tmp, f)
        R = list(csv.DictReader(open(f)))
        out.append({k: np.array([float(x[k]) if x[k] not in ("", "null", None) else np.nan for x in R]) for k in R[0]})
    c, P = out
    for v in P.values(): v[v < -900] = np.nan
    d = [np.hypot((P["ra"] - a) * math.cos(math.radians(dec)), P["dec"] - b) * 3600 for a, b in zip(c["ra"], c["dec"])]
    for b_ in "griz": c[b_] = np.array([P[b_][np.argmin(x)] if x.min() < 1.0 else np.nan for x in d])
    dt = (mjd - Time(2016.0, format="jyear").mjd) / 365.25
    return dict(ra=c["ra"] + np.nan_to_num(c["pmra"]) * dt / 3.6e6 / math.cos(math.radians(dec)), dec=c["dec"] + np.nan_to_num(c["pmdec"]) * dt / 3.6e6, G=c["gmag"], **{b: c[b] for b in "griz"})


def moffat(p, x, y):
    A, x0, y0, a, b, th, c = p; B = 3.0
    ct, st = math.cos(th), math.sin(th); u = (x - x0) * ct + (y - y0) * st; v = -(x - x0) * st + (y - y0) * ct
    return A * (1 + (u / a) ** 2 + (v / b) ** 2) ** -B + c


def fit_star(im, x, y, r, w0=None):
    xi, yi = int(round(x)), int(round(y))
    if xi < r or yi < r or xi >= im.shape[1] - r or yi >= im.shape[0] - r: return None
    s = im[yi - r:yi + r + 1, xi - r:xi + r + 1]
    if not np.isfinite(s).all(): return None
    Y, X = np.mgrid[yi - r:yi + r + 1, xi - r:xi + r + 1]
    a0 = 1.2 * (w0 or 3)
    try: q = least_squares(lambda p: (moffat(p, X, Y) - s).ravel(), [s.max(), x, y, a0, a0, 0.1, 0], x_scale=[abs(s.max()) + 1, 1, 1, 1, 1, 1, abs(s.max()) / 50 + 1], max_nfev=60)
    except Exception: return None
    p = q.x; p[3:5] = np.abs(p[3:5])
    if not (0 < p[0] < 3 * abs(s.max())) or math.hypot(p[1] - x, p[2] - y) > r / 2: return None
    return p, float(np.std(q.fun) / p[0])


def load(path, kind, meta):
    with fits.open(path) as f:
        if kind == "hsc":
            h0, h1 = f[0].header, f[1].header; d = f[1].data.astype(float); mk = f[2].data; hm = f[2].header
            bad = sum(1 << int(hm[b]) for b in ("MP_BAD", "MP_SAT", "MP_NO_DATA", "MP_SUSPECT") if b in hm)
            d[(mk & bad) != 0] = np.nan
            return d, WCS(h1, relax=True), (h0["MJD-STR"] + h0["MJD-END"]) / 2, h0["EXPTIME"], 0.168
        if kind == "cfht":
            h = f[int(meta["hdu"])]; d = h.data.astype(float); H = h.header
            sat = H.get("SATURATE", 60000); d[(d >= sat) | (d <= 0)] = np.nan
            t = Time(f"{meta['date'][:10]}T{meta['utc'].strip().zfill(11)}", scale="utc").mjd
            return d, WCS(H), t + float(meta["exptime"]) / 2 / 86400, float(meta["exptime"]), 0.186
        h0 = f[0].header; h = f[1]; d = h.data.astype(float); d[d > 0.9 * min(h.header.get("SATURATE", 60000), 60000)] = np.nan
        t = Time(h0["DATE-OBS"], scale="utc").mjd
        return d, WCS(h.header), t + (0.53 + h0["EXPTIME"] / 2) / 86400, h0["EXPTIME"], 0.263


def solve_wcs(d, w, C, pix):
    """CFHT Elixir headers carry only a linear mosaic WCS, tens of arcsec off at the edge: match stars to Gaia (offset search,
    then affine TAN fits). Returns the new WCS and the rms ["]."""
    from astropy.wcs.utils import fit_wcs_from_points
    from astropy.coordinates import SkyCoord
    im = np.ascontiguousarray(np.where(np.isfinite(d), d, np.nanmedian(d))); b = sep.Background(im)
    o = sep.extract(im - b.back(), 8, err=b.globalrms, minarea=6)
    o = o[np.argsort(-o["flux"])][:150]; ox, oy = o["x"], o["y"]
    m = (C["G"] < 20.7) & (C["G"] > 14); gx, gy = w.wcs_world2pix(C["ra"][m], C["dec"][m], 0); ra, dec = C["ra"][m], C["dec"][m]
    k0 = (gx > -300) & (gx < d.shape[1] + 300) & (gy > -300) & (gy < d.shape[0] + 300); gx, gy, ra, dec = gx[k0], gy[k0], ra[k0], dec[k0]
    DX, DY = ox[:, None] - gx, oy[:, None] - gy; ax, ay = DX.ravel(), DY.ravel(); k = (abs(ax) < 70 / pix) & (abs(ay) < 70 / pix); ax, ay = ax[k], ay[k]
    n = [(np.hypot(ax - a, ay - c) < 9).sum() for a, c in zip(ax, ay)]; j = int(np.argmax(n)); q = np.hypot(ax - ax[j], ay - ay[j]) < 9
    gx, gy = gx + np.median(ax[q]), gy + np.median(ay[q]); tol = 12
    for it in range(6):
        D = np.hypot(ox[:, None] - gx, oy[:, None] - gy); i = D.argmin(0); ok = D.min(0) < tol
        if ok.sum() < 5: return None, None, int(ok.sum())
        A = np.c_[np.ones(ok.sum()), gx[ok], gy[ok]]; cx, cy = (np.linalg.lstsq(A, v[i[ok]], rcond=None)[0] for v in (ox, oy))
        B = np.c_[np.ones(len(gx)), gx, gy]; gx, gy = B @ cx, B @ cy; tol = max(2.0, tol / 2)
    D = np.hypot(ox[:, None] - gx, oy[:, None] - gy); i = D.argmin(0); ok = D.min(0) < 1.5
    W = fit_wcs_from_points((ox[i[ok]], oy[i[ok]]), SkyCoord(ra[ok], dec[ok], unit="deg"), projection="TAN")
    X, Y = W.all_world2pix(ra[ok], dec[ok], 0)
    return W, float(np.sqrt(np.mean((X - ox[i[ok]]) ** 2 + (Y - oy[i[ok]]) ** 2) / 2) * pix), int(ok.sum())


def prep(path, kind, meta, ra, dec, half=130.0, band=None):
    """half: half-size ["] of the working box for the S/N map (decoys live inside it)."""
    d, w, mid, exp, pix = load(path, kind, meta)
    C = catalogs(ra, dec, mid)
    if kind == "cfht":
        w, _, n = solve_wcs(d, w, C, pix)
        if w is None: return dict(err=f"no WCS match ({n})", mid=mid)
    cx, cy = (float(q) for q in w.all_world2pix(ra, dec, 0))
    R = int(200 / pix)                                       # calibration box
    x0, x1, y0, y1 = max(0, int(cx) - R), min(d.shape[1], int(cx) + R), max(0, int(cy) - R), min(d.shape[0], int(cy) + R)
    im = np.ascontiguousarray(d[y0:y1, x0:x1]); m = ~np.isfinite(im); im = np.where(m, np.nanmedian(im), im)
    bk = sep.Background(im, mask=m, bw=int(20 / pix), bh=int(20 / pix), fw=3, fh=3); im = im - bk.back(); rms = bk.rms()
    imn = np.where(m, np.nan, im)
    sx, sy = (np.asarray(q) - o for q, o in zip(w.all_world2pix(C["ra"], C["dec"], 0), (x0, y0)))
    S = []
    r = int(3.2 / pix)
    for k in range(len(sx)):
        if not (15.5 < C["G"][k] < 20.8): continue
        near = np.hypot((C["ra"] - C["ra"][k]), C["dec"] - C["dec"][k]) * 3600
        if (near < 5).sum() > 1: continue
        q = fit_star(imn, sx[k], sy[k], r, 0.8 / pix)
        if q and q[1] < 0.06: S.append((k, *q[0]))
    if len(S) < 4: return dict(err=f"{len(S)} stars", mid=mid)
    S = np.array(S); k = S[:, 0].astype(int)
    a = np.sqrt(S[:, 4] * S[:, 5]); ok = np.abs(a - np.median(a)) < 0.2 * np.median(a)
    dx, dy = S[:, 2] - sx[k], S[:, 3] - sy[k]
    mx, my = np.median(dx[ok]), np.median(dy[ok]); ok &= np.hypot(dx - mx, dy - my) * pix < 0.25
    mx, my = np.median(dx[ok]), np.median(dy[ok])
    aM, aL = np.median(np.maximum(S[ok, 4], S[ok, 5])), np.median(np.minimum(S[ok, 4], S[ok, 5]))
    # orientation from the summed stars
    n = r; T = np.zeros((2 * n + 1, 2 * n + 1)); Y, X = np.mgrid[-n:n + 1, -n:n + 1]
    for s in S[ok]:
        T += map_coordinates(im, [Y + s[3], X + s[2]], order=3, mode="nearest") / s[1] - s[7] / s[1]
    T /= ok.sum(); q = fit_star(T, n, n, n - 1, 0.8 / pix)
    if not q: return dict(err="no psf", mid=mid)
    p = q[0]; fw = 2 * math.sqrt(p[3] * p[4]) * math.sqrt(2 ** (1 / 3) - 1) * pix
    psf = moffat([1, 0, 0, p[3], p[4], p[5], 0], X, Y); psf[np.hypot(X, Y) > n] = 0; psf /= psf.sum()
    # inverse-variance matched filter
    iv = np.where(m, 0, 1 / rms ** 2)
    num = fftconvolve(im * iv, psf[::-1, ::-1], mode="same"); den = fftconvolve(iv, psf[::-1, ::-1] ** 2, mode="same")
    good = den > 0.8 * np.median(den[den > 0]); F = np.where(good, num / np.maximum(den, 1e-30), np.nan); E = np.where(good, np.maximum(den, 1e-30) ** -0.5, np.nan)
    SN = F / E; v = SN[np.isfinite(SN)]; sc = (np.percentile(v, 50) - np.percentile(v, 15.87)); sc = max(sc, 1.0); off = np.percentile(v, 50)
    # zero point: matched-filter flux of the Gaia stars against PS1
    zs = []
    for s, kk in zip(S[ok], k[ok]):
        f = map_coordinates(np.nan_to_num(F), [[s[3]], [s[2]]], order=3)[0]
        b = band if band in "griz" else {"Y": "z"}.get(band, "r")      # Y on PS1 z, VR and N540 on PS1 r (N708 enters as i): zero points good to ~0.2 mag
        if f > 0 and np.isfinite(C[b][kk]) and 16.5 < C[b][kk] < 20.8: zs.append(C[b][kk] + 2.5 * math.log10(f))
    zp = float(np.median(zs)) if len(zs) >= 3 else np.nan
    return dict(F=F, E=E * sc, w=w, ox=x0 - mx, oy=y0 - my, mid=mid, exp=exp, pix=pix, fwhm=fw, psf=psf, stars=np.c_[S[ok, 2], S[ok, 3], (dx[ok] - mx) * pix, (dy[ok] - my) * pix], nstar=int(ok.sum()), zp=zp, nzp=len(zs), zp_sd=float(np.std(zs)) if zs else np.nan,
                tie=[float(mx * pix), float(my * pix)], tie_rms=[float(np.std(dx[ok]) * pix), float(np.std(dy[ok]) * pix)], sn_scale=float(sc), im=im, x0=x0, y0=y0, lim5=float(zp - 2.5 * math.log10(5 * np.nanmedian(E * sc))) if zs else None)


def sample(P, ra, dec):
    """Flux and noise at sky positions (arrays), nan off the data. The Gaia tie is applied."""
    x, y = P["w"].all_world2pix(np.asarray(ra, float).ravel(), np.asarray(dec, float).ravel(), 0)
    x, y = x - P["ox"], y - P["oy"]
    f = map_coordinates(P["F"], [y, x], order=1, cval=np.nan); e = map_coordinates(P["E"], [y, x], order=1, cval=np.nan)
    return f.reshape(np.shape(ra)), e.reshape(np.shape(ra))


def grid(ra, dec, half, step):
    q = np.arange(-half, half + step / 2, step); N, E = np.meshgrid(q, q, indexing="ij")
    return ra + E / 3600 / math.cos(math.radians(dec)), dec + N / 3600, E, N
