"""VST-ATLAS u image of 2020-01-28 minus the 2021 DECam u images, at the radio position.

Usage: python vst_u.py WORKDIR  (run decam_diff.py first; it fetches the DECam frames)
Prints the difference flux in microJy with its scatter at blank positions and on field galaxies.
"""
import glob, os, sys, warnings
import numpy as np, requests
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from scipy.ndimage import gaussian_filter, map_coordinates

warnings.filterwarnings("ignore")
EV = (208.247024, -21.693183)
URL = "https://dataportal.eso.org/dataPortal/file/"
PX, NX, NY, X0, Y0 = 0.213, 2000, 1800, 1000, 900


def grid():
    w = WCS(naxis=2)
    w.wcs.ctype, w.wcs.crval, w.wcs.crpix, w.wcs.cdelt = ["RA---TAN", "DEC--TAN"], list(EV), [X0 + 1, Y0 + 1], [-PX / 3600, PX / 3600]
    yy, xx = np.indices((NY, NX))
    return w, w.all_pix2world(xx, yy, 0)


def put(d, w, AD):
    x, y = w.all_world2pix(*AD, 0)
    o = map_coordinates(d, [y, x], order=3, cval=np.nan)
    o[(x < 4) | (y < 4) | (x > d.shape[1] - 5) | (y > d.shape[0] - 5)] = np.nan
    return o - np.nanmedian(o)


def main(work):
    vst = [f for f in glob.glob(work + "/vst/*.fits*")][0]
    W, AD = grid()
    H = fits.open(vst)
    for h in H[1:]:
        x, y = WCS(h.header).all_world2pix(*EV, 0)
        if 0 < x < h.shape[1] and 0 < y < h.shape[0]:
            break
    v = put(h.data.astype(float), WCS(h.header), AD) * 10 ** (-0.4 * (h.header["PHOTZP"] - 23.9))
    t = Table.read(work + "/tractor-2083m217.fits")
    t = t[t["brick_primary"]]
    tx, ty = (np.asarray(q) for q in W.all_world2pix(t["ra"], t["dec"], 0))
    g = 22.5 - 2.5 * np.log10(np.clip(np.asarray(t["flux_g"]), 1e-3, None))
    ins = (tx > 45) & (ty > 45) & (tx < NX - 45) & (ty < NY - 45)
    S = ins & np.asarray(t["type"] == "PSF") & (g > 15.5) & (g < 19)

    def ap(im, xy, r):
        a = CircularAperture(xy, r / PX)
        b = [np.nanmedian(m.get_values(im)) if len(m.get_values(im)) else np.nan for m in CircularAnnulus(xy, 6 / PX, 9 / PX).to_mask("center")]
        return np.array(aperture_photometry(im, a)["aperture_sum"]) - np.array(b) * a.area

    def fwhm(im):
        q = [ap(im, np.c_[tx[S], ty[S]], r) for r in (0.8, 3.)]
        f = np.nanmedian(q[0] / q[1])                      # Gaussian: 1 - exp(-4 ln2 (r/FWHM)^2)
        return 0.8 * np.sqrt(-4 * np.log(2) / np.log(1 - f))
    sv = ap(v, np.c_[tx[S], ty[S]], 3.)
    U = []
    for f in sorted(glob.glob(work + "/decam/*_u_*")):
        h = fits.open(f)
        u = put(h[1].data.astype(float), WCS(h[1].header), AD)
        k = sv / ap(u, np.c_[tx[S], ty[S]], 3.)
        ok = np.isfinite(k) & (k > 0)
        if not np.isfinite(u[Y0 - 45:Y0 + 46, X0 - 45:X0 + 46]).all():
            print("does not cover", os.path.basename(f)); continue
        U.append(u * np.median(k[ok]))
        print(os.path.basename(f), "MJD %.2f" % h[0].header["MJD-OBS"], "stars", ok.sum(), "scale scatter %.3f" % (1.4826 * np.median(abs(k[ok] / np.median(k[ok]) - 1))))
    R = np.nanmean(U, 0)
    fv, fr = fwhm(v), fwhm(R)
    s = np.sqrt(abs(fv ** 2 - fr ** 2)) / 2.355 / PX
    ok = np.isfinite(v) & np.isfinite(R)
    print("common area %.1f arcmin2" % (ok.sum() * PX ** 2 / 3600))
    a, b = np.nan_to_num(v), np.nan_to_num(R)
    a, b = (gaussian_filter(a, s), b) if fv < fr else (a, gaussian_filter(b, s))
    d = np.where(ok, a - b, np.nan)
    r = 1.2
    corr = np.nanmedian(ap(a, np.c_[tx[S], ty[S]], 3.) / ap(a, np.c_[tx[S], ty[S]], r))
    f0 = ap(d, [(X0, Y0)], r)[0] * corr
    rng = np.random.default_rng(1)
    B = ap(d, np.c_[rng.uniform(50, NX - 50, 1500), rng.uniform(50, NY - 50, 1500)], r) * corr
    B = B[np.isfinite(B)]
    G = ins & np.asarray(t["type"] != "PSF") & (g > 19) & (g < 21) & (np.hypot(tx - X0, ty - Y0) > 60)
    q = ap(d, np.c_[tx[G], ty[G]], r) * corr
    q = q[np.isfinite(q)]
    mad = lambda z: 1.4826 * np.median(abs(z - np.median(z)))
    print("FWHM VST %.2f DECam %.2f; aperture correction %.2f" % (fv, fr, corr))
    print("u difference 2020-01-28 minus 2021: %.2f uJy; blank median %.2f scatter %.2f (n=%d); galaxies median %.2f scatter %.2f (n=%d)"
          % (f0, np.median(B), mad(B), len(B), np.median(q), mad(q), len(q)))
    print("blank positions at or above the target value: %d of %d" % ((B >= f0).sum(), len(B)))
    print("galaxy total u (3 arcsec aperture) VST %.2f, DECam %.2f uJy" % (ap(a, [(X0, Y0)], 3.)[0], ap(b, [(X0, Y0)], 3.)[0]))


if __name__ == "__main__":
    main(sys.argv[1])
