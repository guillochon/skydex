"""Position of the 2020-02-10 DECam source in the Gaia frame, with an injection test of the centroid error.

Usage: python decam_position.py WORKDIR  (after decam_diff.py, vlass.py). Writes decam_position.json.
Uses native pixels of the event image minus the PSF-matched mean of the other z images.
"""
import glob, json, os, re, sys, warnings
import numpy as np, requests, io
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
OUT = os.path.dirname(os.path.abspath(__file__))
P, GAL = (208.24703673, -21.69317152), (208.247349, -21.693336)
PX, N = 0.262, 700


def gaia(work):
    fn = work + "/gaia.csv"
    if not os.path.exists(fn):
        q = f"SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({P[0]},{P[1]},0.05))"
        r = requests.get("https://gea.esac.esa.int/tap-server/tap/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=90)
        r.raise_for_status()
        open(fn, "w").write(r.text)
    return Table.read(fn, format="ascii.csv")


def main(work):
    W = WCS(naxis=2)
    W.wcs.ctype, W.wcs.crval, W.wcs.crpix, W.wcs.cdelt = ["RA---TAN", "DEC--TAN"], list(P), [N / 2 + .5] * 2, [-PX / 3600, PX / 3600]
    yy, xx = np.indices((N, N))
    AD = W.all_pix2world(xx, yy, 0)
    t = Table.read(work + "/tractor-2083m217.fits")
    t = t[t["brick_primary"]]
    tx, ty = (np.asarray(v) for v in W.all_world2pix(t["ra"], t["dec"], 0))
    z = 22.5 - 2.5 * np.log10(np.clip(np.asarray(t["flux_z"]), 1e-3, None))
    S = np.asarray(t["type"] == "PSF") & (z > 16) & (z < 19.5) & (tx > 40) & (ty > 40) & (tx < N - 40) & (ty < N - 40)

    def cen(im, x, y, s0, h=7):
        ix, iy = round(float(x)), round(float(y))
        c = im[iy - h:iy + h + 1, ix - h:ix + h + 1]
        Y, X = np.mgrid[-h:h + 1, -h:h + 1]
        f = lambda p: (p[0] * np.exp(-((X - p[1]) ** 2 + (Y - p[2]) ** 2) / 2 / p[3] ** 2) + p[4] - c).ravel()
        r = least_squares(f, [c[h - 1:h + 2, h - 1:h + 2].mean(), x - ix, y - iy, s0, 0])
        return r.x[1] + ix, r.x[2] + iy, r.x[0], abs(r.x[3]) * 2.355 * PX
    im = {}
    for fn in sorted(glob.glob(work + "/decam/*_z_*")):
        h = fits.open(fn)
        d = h[1].data.astype(float)
        x, y = WCS(h[1].header).all_world2pix(*AD, 0)
        o = map_coordinates(d, [y, x], order=3, cval=np.nan)
        o[(x < 5) | (y < 5) | (x > d.shape[1] - 6) | (y > d.shape[0] - 6)] = np.nan
        o -= np.nanmedian(o)
        xy = np.c_[tx[S], ty[S]]
        a = CircularAperture(xy, 2.5 / PX)
        q = np.array(aperture_photometry(o, a)["aperture_sum"]) / np.asarray(t["flux_z"])[S]
        q = q[np.isfinite(q) & (q > 0)]
        o /= np.median(q)
        w = [cen(o, *c, 1.5)[3] for c in xy if np.isfinite(o[int(c[1]) - 8:int(c[1]) + 9, int(c[0]) - 8:int(c[0]) + 9]).all()]
        im[os.path.basename(fn)] = (o, np.median(w))
    ek = [k for k in im if "200210_055943" in k][0]
    ref = [v for k, v in im.items() if k != ek and np.isfinite(v[0]).mean() > .85]
    R = np.mean([v[0] for v in ref], 0)
    wr = np.median([cen(R, *c, 1.5)[3] for c in np.c_[tx[S], ty[S]] if np.isfinite(R[int(c[1]) - 8:int(c[1]) + 9, int(c[0]) - 8:int(c[0]) + 9]).all()])
    a, wa = im[ek]
    s = np.sqrt(abs(wa ** 2 - wr ** 2)) / 2.355 / PX
    ok = np.isfinite(a) & np.isfinite(R)
    a, R = np.nan_to_num(a), np.nan_to_num(R)
    a, R = (gaussian_filter(a, s), R) if wa < wr else (a, gaussian_filter(R, s))
    df, fw = np.where(ok, a - R, np.nan), max(wa, wr)
    s0 = fw / 2.355 / PX
    g, dt = gaia(work), 2020.11 - 2016.0
    pm = lambda c: np.array(np.ma.filled(np.ma.array(g[c], dtype=float), 0.0))
    ra = np.asarray(g["ra"]) + np.nan_to_num(pm("pmra")) * dt / 3.6e6 / np.cos(np.radians(P[1]))
    de = np.asarray(g["dec"]) + np.nan_to_num(pm("pmdec")) * dt / 3.6e6
    D = []
    for x, y, m in zip(*W.all_world2pix(ra, de, 0), g["phot_g_mean_mag"]):
        if 20 < x < N - 20 and 20 < y < N - 20 and m < 20.3 and ok[int(y) - 8:int(y) + 9, int(x) - 8:int(x) + 9].all():
            c = cen(a, x, y, s0)
            if .6 * fw < c[3] < 1.6 * fw and np.hypot(c[0] - x, c[1] - y) < 2:
                D.append((-(c[0] - x) * PX, (c[1] - y) * PX))
    D = np.array(D)
    m = np.median(D, 0)
    x0, y0 = (float(v) for v in W.all_world2pix(*P, 0))
    c = cen(df, x0, y0, s0)
    px, py = c[0] + m[0] / PX, c[1] - m[1] / PX
    r, d = (float(v) for v in W.all_pix2world(px, py, 0))
    rng, Q = np.random.default_rng(4), []
    for u, v in rng.uniform(60, N - 60, (400, 2)):
        iu, iv = round(u), round(v)
        c1 = df[iv - 20:iv + 21, iu - 20:iu + 21].copy()
        if not np.isfinite(c1).all() or abs(c1).max() > .4:
            continue
        Y, X = np.mgrid[-20:21, -20:21]
        q = cen(c1 + c[2] * (c[3] / fw) ** 2 * np.exp(-((X - (u - iu)) ** 2 + (Y - (v - iv)) ** 2) / 2 / s0 ** 2), 20 + u - iu, 20 + v - iv, s0)
        Q.append((q[0] - 20 - u + iu, q[1] - 20 - v + iv, q[3]))
    Q = np.array(Q)
    ce = 1.4826 * np.median(abs(Q[:, :2]), 0) * PX
    tie = 1.2533 * D.std(0, ddof=1) / np.sqrt(len(D))
    err = np.hypot(ce, tie)
    V = json.load(open(OUT + "/vlass_results.json"))
    off = lambda q: ((r - q[0]) * 3600 * np.cos(np.radians(d)), (d - q[1]) * 3600)
    res = dict(gaia_stars=len(D), decam_minus_gaia=[round(float(v), 3) for v in m], star_scatter=[round(float(v), 3) for v in D.std(0, ddof=1)],
               psf_fwhm=round(float(fw), 2), source_fwhm=round(float(c[3]), 2), injected_fwhm_16_50_84=[round(float(v), 2) for v in np.percentile(Q[:, 2], [16, 50, 84])],
               injected_fwhm_fraction_above_source=round(float((Q[:, 2] >= c[3]).mean()), 3), n_injected=len(Q),
               ra=round(r, 6), dec=round(d, 6), err_e=round(float(err[0]), 3), err_n=round(float(err[1]), 3),
               from_radio_e_n=[round(float(v), 3) for v in off((208.247003, -21.693155))], from_galaxy_e_n=[round(float(v), 3) for v in off(GAL)])
    print(json.dumps(res, indent=1)); print("vlass keys", list(V))
    json.dump(res, open(OUT + "/decam_position.json", "w", newline="\n"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
