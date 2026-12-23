"""Difference photometry of every public DECam exposure of J135259-2141 at the radio position.

Usage: python decam_diff.py WORKDIR
WORKDIR/decam holds one CCD per exposure (see fetch), WORKDIR/tractor-2083m217.fits is the Legacy DR10 catalogue.
Each image is resampled to one grid, scaled to Legacy DR10 star fluxes and compared with the mean of the other
exposures in the same band. Exposures of the same night are never used in each other's reference,
and the 2020-02-10 image is in no reference. Fluxes in nMgy (22.5 mag = 1).
"""
import csv, glob, io, json, os, re, sys, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, requests
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from scipy.ndimage import gaussian_filter, map_coordinates, shift
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")
OUT = os.path.dirname(os.path.abspath(__file__))
P = (208.24703673, -21.69317152)
PX, N, H = 0.262, 700, 8
EVENT = "200210_055943"          # the one image with a new source; never used as a reference
NOIR = "https://astroarchive.noirlab.edu/api/"


def fetch(work):
    os.makedirs(work + "/decam", exist_ok=True)
    rows = requests.get(NOIR + "sia/vohdu", timeout=90, params=dict(POS=f"{P[0]},{P[1]}", SIZE=0.002, format="json", limit=3000, VERB=3)).json()[1:]
    pick = {}
    for x in rows:
        if x["proc_type"] == "instcal" and x["prod_type"] == "image":
            k = x["file_dateobs"][:16]
            if k not in pick or "_v1" in x["archive_filename"]:
                pick[k] = x

    def one(x):
        n = f"{work}/decam/" + x["archive_filename"].split("/")[-1]
        if os.path.exists(n):
            return
        for off in (1, -1):               # the archive's HDU index and retrieve index differ by one
            r = requests.get(x["url"].split("?")[0] + f"?hdus=0,{x['hdu_idx'] + off}", timeout=300)
            h = fits.open(io.BytesIO(r.content))[1]
            a, b = WCS(h.header).all_world2pix(*P, 0)
            if 0 < a < h.shape[1] and 0 < b < h.shape[0]:
                open(n, "wb").write(r.content)
                return
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(one, pick.values()))
    t = work + "/tractor-2083m217.fits"
    if not os.path.exists(t):
        u = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/208/tractor-2083m217.fits"
        open(t, "wb").write(requests.get(u, timeout=300).content)


def main(work):
    fetch(work)
    t = Table.read(work + "/tractor-2083m217.fits")
    t = t[t["brick_primary"]]
    W = WCS(naxis=2)
    W.wcs.ctype, W.wcs.crval, W.wcs.crpix, W.wcs.cdelt = ["RA---TAN", "DEC--TAN"], list(P), [N / 2 + .5] * 2, [-PX / 3600, PX / 3600]
    yy, xx = np.indices((N, N))
    A, D = W.all_pix2world(xx, yy, 0)
    tx, ty = W.all_world2pix(t["ra"], t["dec"], 0)
    x0, y0 = (float(v) for v in W.all_world2pix(*P, 0))
    inside = (tx > 30) & (ty > 30) & (tx < N - 30) & (ty < N - 30)
    im = {}
    for f in sorted(glob.glob(work + "/decam/*.fits.fz")):
        h = fits.open(f)
        d, w, band = h[1].data.astype(float), WCS(h[1].header), re.search(r"_oo\w_(\w+?)_", f).group(1)
        lb = {"VR": "r", "u": "g", "Y": "z"}.get(band, band)
        m = 22.5 - 2.5 * np.log10(np.clip(t["flux_" + lb], 1e-3, None))
        st = np.asarray(inside & (t["type"] == "PSF") & (m > 16) & (m < 19.5))
        x, y = w.all_world2pix(A, D, 0)
        o = map_coordinates(d, [y, x], order=3, cval=np.nan)
        o[(x < 5) | (y < 5) | (x > d.shape[1] - 6) | (y > d.shape[0] - 6)] = np.nan
        o -= np.nanmedian(o)
        xy = np.c_[tx[st], ty[st]]
        sky = np.array([np.median(v[np.isfinite(v)]) if (v := CircularAnnulus(c, 5 / PX, 8 / PX).to_mask("center").get_values(o)).size else 0 for c in xy])
        ap = CircularAperture(xy, 2.5 / PX)
        q = np.array((aperture_photometry(np.nan_to_num(o), ap)["aperture_sum"] - sky * ap.area) / t["flux_" + lb][st])
        good = np.array([np.isfinite(o[int(b) - 9:int(b) + 10, int(a) - 9:int(a) + 10]).all() for a, b in zip(tx[st], ty[st])]) & (q > 0)
        if good.sum() < 4 or not np.isfinite(o[int(y0) - 12:int(y0) + 13, int(x0) - 12:int(x0) + 13]).all():
            print("skipped", os.path.basename(f), good.sum())
            continue
        zp = np.median(q[good])
        im[os.path.basename(f)] = dict(d=o / zp, band=band, mjd=h[0].header["MJD-OBS"], exp=h[0].header["EXPTIME"],
                                       zsc=1.4826 * np.median(abs(q[good] / zp - 1)), star=np.asarray(st), m=np.asarray(m))

    def psf(a, k):
        s = []
        for x, y, m in zip(tx[im[k]["star"]], ty[im[k]["star"]], im[k]["m"][im[k]["star"]]):
            ix, iy = round(float(x)), round(float(y))
            c = a[iy - H:iy + H + 1, ix - H:ix + H + 1]
            if m < 19.3 and c.shape == (2 * H + 1,) * 2 and np.isfinite(c).all() and not (c == 0).any() and c[5:12, 5:12].sum() > 0:
                c = shift(c, (iy - y, ix - x))
                s.append(c / c.sum())
        p = np.median(s, 0)
        p /= p.sum()
        return p, 2 * np.sqrt((p > p.max() / 2).sum() / np.pi) * PX, len(s)

    rows = []
    for k in im:
        a, night = im[k]["d"], int(im[k]["mjd"] - 0.6)
        ref = [im[j]["d"] for j in im if im[j]["band"] == im[k]["band"] and int(im[j]["mjd"] - 0.6) != night
               and EVENT not in j and np.isfinite(im[j]["d"]).mean() > .8 and im[j]["zsc"] < .05]
        row = dict(file=k, mjd=round(im[k]["mjd"], 5), band=im[k]["band"], exptime=im[k]["exp"], n_ref=len(ref), zp_scatter=round(float(im[k]["zsc"]), 3))
        if im[k]["zsc"] > .05 or not ref:
            rows.append(row); print("no difference", row); continue
        R = np.mean(ref, 0)
        _, fa, _ = psf(a, k)
        _, fr, _ = psf(R, k)
        s = np.sqrt(abs(fa ** 2 - fr ** 2)) / 2.355 / PX
        mask = np.isfinite(a) & np.isfinite(R)
        a, R = (gaussian_filter(np.nan_to_num(a), s), np.nan_to_num(R)) if fa < fr else (np.nan_to_num(a), gaussian_filter(np.nan_to_num(R), s))
        df = np.where(mask, a - R, np.nan)
        p, fw, ns = psf(np.where(mask, a, np.nan), k)

        def flux(x, y):
            ix, iy = round(float(x)), round(float(y))
            c = df[iy - H:iy + H + 1, ix - H:ix + H + 1]
            if c.shape != p.shape or not np.isfinite(c).all():
                return np.nan
            q = shift(p, (y - iy, x - ix))
            return np.linalg.lstsq(np.c_[q.ravel(), np.ones(q.size)], c.ravel(), rcond=None)[0][0]
        rng = np.random.default_rng(2)
        nul = np.array([flux(*q) for q in rng.uniform(40, N - 40, (600, 2))])
        nul = nul[np.isfinite(nul)]
        e = 1.4826 * np.median(abs(nul - np.median(nul)))
        m = im[k]["m"]
        g = np.asarray((t["type"] != "PSF") & (m > 19) & (m < 20.8) & inside) & (np.hypot(tx - x0, ty - y0) > 20)
        G = np.array([flux(x, y) for x, y in zip(tx[g], ty[g])])
        G = G[np.isfinite(G)]
        eg = 1.4826 * np.median(abs(G - np.median(G))) if len(G) > 4 else np.nan
        f0 = flux(x0, y0)
        row.update(fwhm=round(float(fw), 2), diff_nMgy=round(float(f0), 3), err_blank=round(float(e), 3), err_galaxies=round(float(eg), 3), n_galaxies=len(G))
        rows.append(row); print(row)
        if EVENT in k:
            np.save(work + "/cut.npy", np.array([z[int(y0) - 30:int(y0) + 31, int(x0) - 30:int(x0) + 31] for z in (a, R, df)]))
    keys = max(rows, key=len).keys()
    with open(OUT + "/decam_diff.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, keys, lineterminator="\n"); w.writeheader(); w.writerows(sorted(rows, key=lambda r: r["mjd"]))


if __name__ == "__main__":
    main(sys.argv[1])
