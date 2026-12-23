"""Season stacks of the ZTF difference images at the radio position against stacks at fixed control positions.

Usage: python ztf_seasons.py WORKDIR  (after ztf_diff.py and decam_diff.py). Writes ztf_seasons.csv.
Controls are 1) empty sky and 2) Legacy galaxies of r = 18.5-21.5 in the same 100-arcsec cutouts. Flux in microJy.
"""
import csv, glob, io, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from scipy.ndimage import shift

OUT = os.path.dirname(os.path.abspath(__file__))
C = (208.247003, -21.693155)


def controls(work):
    t = Table.read(work + "/tractor-2083m217.fits")
    t = t[t["brick_primary"]]
    r = 22.5 - 2.5 * np.log10(np.clip(np.asarray(t["flux_r"]), 1e-3, None))
    e = (np.asarray(t["ra"]) - C[0]) * 3600 * np.cos(np.radians(C[1]))
    n = (np.asarray(t["dec"]) - C[1]) * 3600
    b = (abs(e) < 42) & (abs(n) < 42) & (np.hypot(e, n) > 8)
    g = b & np.asarray(t["type"] != "PSF") & (r > 18.5) & (r < 21.5)
    br = r < 22
    sky = [(x, y) for x in range(-40, 41, 5) for y in range(-40, 41, 5)
           if np.hypot(x, y) > 9 and np.hypot(e[br] - x, n[br] - y).min() > 4]
    return [(0., 0.)] + sky + list(zip(e[g], n[g])), len(sky), int(g.sum())


def one(a):
    row, pos, work = a
    try:
        s = f"{work}/ztf/{row['image']}"
        h = [x for x in fits.open(s + "_d.fits") if x.data is not None and x.data.ndim == 2][0]
        P, D, w = fits.getdata(s + "_p.fits").astype(float), h.data.astype(float), WCS(h.header)
        k, n = 10 ** (-0.4 * (h.header["MAGZP"] - 23.9)), P.shape[0] // 2
        out = []
        for e, nn in pos:
            x, y = (float(v) for v in w.all_world2pix(C[0] + e / 3600 / np.cos(np.radians(C[1])), C[1] + nn / 3600, 0))
            ix, iy = round(x), round(y)
            S = shift(P, (y - iy, x - ix), order=3)
            S = (S / S.sum())[n - 5:n + 6, n - 5:n + 6]
            A = D[max(iy - 5, 0):iy + 6, max(ix - 5, 0):ix + 6]
            out.append(np.linalg.lstsq(np.c_[S.ravel(), np.ones(S.size)], A.ravel(), rcond=None)[0][0] * k if A.shape == S.shape and np.isfinite(A).all() else np.nan)
        return out
    except Exception:
        return [np.nan] * len(pos)


def main(work):
    R = [r for r in csv.DictReader(open(OUT + "/ztf_diff.csv")) if r["status"] == "ok" and int(r["infobits"]) < 33554432 and float(r["maglimit"]) > 19]
    pos, ns, ng = controls(work)
    with ProcessPoolExecutor(2) as ex:
        F = np.array(list(ex.map(one, [(r, pos, work) for r in R], chunksize=10)))
    t, b = np.array([float(r["mjd"]) for r in R]), np.array([r["band"] for r in R])
    s = 1.4826 * np.nanmedian(abs(F[:, 1:ns + 1] - np.nanmedian(F[:, 1:ns + 1], 1)[:, None]), 1)
    np.savez(work + "/ztf_controls.npz", F=F, t=t, b=b, s=s, ns=ns, ng=ng, pos=np.array(pos))
    rows = []
    span = [("2018-19", 58200, 58750)] + [("2020 Mar-Jul", 58905, 59060)] + [(f"{y}", 58849 + 365.25 * (y - 2020), 58849 + 365.25 * (y - 2019)) for y in range(2021, 2027)]
    for band in ("zg", "zr"):
        for name, a, z in span:
            k = (b == band) & (t > a) & (t < z)
            if k.sum() < 3:
                continue
            w = (s[k] ** -2)[:, None]
            f = np.nansum(w * F[k], 0) / np.nansum(w * np.isfinite(F[k]), 0)
            sky, gal = f[1:ns + 1], f[ns + 1:]
            e = 1.4826 * np.median(abs(sky - np.median(sky)))
            rows.append(dict(band=band, season=name, n_images=int(k.sum()), flux=round(f[0], 2), formal_err=round(float(w.sum() ** -.5), 2), sky_median=round(np.median(sky), 2),
                             sky_scatter=round(e, 2), n_sky=ns, sky_at_or_above=int((sky >= f[0]).sum()), galaxy_median=round(float(np.nanmedian(gal)), 2),
                             galaxy_max=round(float(np.nanmax(gal)), 2), n_galaxies=ng, galaxies_at_or_above=int((gal >= f[0]).sum())))
            print(rows[-1])
    with open(OUT + "/ztf_seasons.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1])
