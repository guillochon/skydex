"""PSF photometry on public ZTF difference images at the radio position, a mirror position and the galaxy.

Usage: python ztf_diff.py WORKDIR
Lists the public science exposures up to MJD 60050 (2023-04-15; IRSA), fetches 100-arcsec difference cutouts and their PSFs into WORKDIR/ztf,
and writes ztf_diff.csv. Fluxes in microJy. `scale` is the scatter of the same fit at empty positions.
"""
import concurrent.futures as cf, csv, io, os, sys, time
import numpy as np, requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift

OUT = os.path.dirname(os.path.abspath(__file__))
B = "https://irsa.ipac.caltech.edu/ibe/"
RA, DEC = 208.247003, -21.693155                       # frame-corrected VLASS position
LAST = 60050
GAL = (208.247349, -21.693336)                         # Tractor centre
POS = dict(radio=(RA, DEC), mirror=(2 * GAL[0] - RA, 2 * GAL[1] - DEC))


def get(u, fn, params=None):
    if os.path.exists(fn):
        return open(fn, "rb").read()
    for k in range(6):
        try:
            r = requests.get(u, params=params, timeout=60)
            if r.status_code == 200:
                open(fn, "wb").write(r.content)
                return r.content
            if r.status_code == 404:
                return None
        except requests.RequestException:
            pass
        time.sleep(2 + 3 * k)
    raise IOError("failed " + u.split("/")[-1])


def one(r, work):
    f = r["filefracday"]
    stem = f"ztf_{f}_{int(r['field']):06d}_{r['filtercode']}_c{int(r['ccdid']):02d}_o_q{r['qid']}"
    base = f"{B}data/ztf/products/sci/{f[:4]}/{f[4:8]}/{f[8:]}/{stem}"
    out = dict(mjd=round(float(r["obsjd"]) - 2400000.5, 5), band=r["filtercode"], field=r["field"], seeing=r["seeing"],
               maglimit=r["maglimit"], infobits=r["infobits"], image=stem)
    try:
        d = get(base + "_scimrefdiffimg.fits.fz", f"{work}/ztf/{stem}_d.fits",
                dict(center=f"{RA},{DEC}", size="100arcsec", gzip="false"))
        p = get(base + "_diffimgpsf.fits", f"{work}/ztf/{stem}_p.fits")
        if d is None or p is None:
            return dict(out, status="no difference image")
        h = [x for x in fits.open(io.BytesIO(d)) if x.data is not None and x.data.ndim == 2][0]
        P, D, H, w = fits.open(io.BytesIO(p))[0].data.astype(float), h.data.astype(float), h.header, WCS(h.header)
        n = P.shape[0] // 2

        def fit(x, y):
            ix, iy = round(x), round(y)
            S = shift(P, (y - iy, x - ix), order=3)
            S = (S / S.sum())[n - 5:n + 6, n - 5:n + 6]
            A = D[iy - 5:iy + 6, ix - 5:ix + 6]
            if A.shape != S.shape or not np.isfinite(A).all():
                return np.nan
            return np.linalg.lstsq(np.c_[S.ravel(), np.ones(S.size)], A.ravel(), rcond=None)[0][0]
        k = 10 ** (-0.4 * (H["MAGZP"] - 23.9))
        xy = {q: tuple(float(v) for v in w.all_world2pix(*c, 0)) for q, c in POS.items()}
        x0, y0 = xy["radio"]
        g = np.array([fit(float(a), float(b)) for a in range(8, D.shape[1] - 8, 7) for b in range(8, D.shape[0] - 8, 7)
                      if np.hypot(a - x0, b - y0) > 12])
        g = g[np.isfinite(g)]
        fl = {q: round(fit(*c) * k, 2) for q, c in xy.items()}
        return dict(out, flux=fl["radio"], flux_mirror=fl["mirror"], scale=round(1.4826 * np.median(abs(g - np.median(g))) * k, 2),
                    n_empty=len(g), status="ok" if np.isfinite(fl["radio"]) else "masked")
    except Exception as e:
        return dict(out, status="error " + repr(e)[:80])


def main(work):
    os.makedirs(work + "/ztf", exist_ok=True)
    m = get(B + "search/ztf/products/sci", work + "/ztf_meta.csv", dict(POS=f"{RA},{DEC}", ct="csv",
            COLUMNS="filefracday,obsjd,filtercode,field,ccdid,qid,seeing,maglimit,infobits")).decode()
    rows = sorted((r for r in csv.DictReader(io.StringIO(m)) if float(r["obsjd"]) - 2400000.5 < LAST), key=lambda r: abs(float(r["obsjd"]) - 2458889.75))
    with cf.ThreadPoolExecutor(6) as ex:
        R = list(ex.map(lambda r: one(r, work), rows))
    keys = ["mjd", "band", "field", "flux", "flux_mirror", "scale", "seeing", "maglimit", "infobits", "n_empty", "status", "image"]
    with open(OUT + "/ztf_diff.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, keys, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(R, key=lambda r: r["mjd"]))
    print({s: sum(r["status"][:9] == s for r in R) for s in {r["status"][:9] for r in R}})


if __name__ == "__main__":
    main(sys.argv[1])
