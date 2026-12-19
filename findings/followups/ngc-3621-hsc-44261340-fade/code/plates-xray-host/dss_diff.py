"""Same-band DSS plate differences at HSC 44261340: POSS-I O (1957) vs SERC-J (1978) in B, and POSS-I E (1957)
vs AAO-SES (1992) in R. The steady galaxy light cancels, so a transient point source at either epoch shows
as a residual of either sign.

For each pair: both plates are cut to 4' around the target and reprojected onto the coarser grid
(the 1957 plate), each plate is smoothed with a Gaussian so both have the worse stellar FWHM (from
isolated Gaia stars), and the sharper plate is mapped to the other by a robust linear fit over the 4' box
(the faint end of plate response is close to linear). Residual fluxes in 3" apertures (sky 6-9") at
the target and at 400 random positions on the disk 45-110" from the nucleus give the noise; the limit
is 3 sigma (plus any positive residual), converted to mag with the 1957 plate's calibration from
dss_limits.py (same aperture). Run after dss_limits.py:

uv run --no-project -q --with astropy,photutils,numpy,scipy,reproject,psutil python dss_diff.py
"""
import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.table import Table
from astropy.wcs import WCS
from reproject import reproject_interp
from scipy.ndimage import gaussian_filter

import dss_limits as D

try:
    import psutil
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception:
    pass

HERE = Path(__file__).resolve().parent
T = SkyCoord(D.RA, D.DEC, unit="deg")
PAIRS = [("b", "poss1_blue", "poss2ukstu_blue"), ("r", "poss1_red", "poss2ukstu_red")]


def load(name, size=4.0):
    h = fits.open(D.CACHE / f"{name}.fits")[0]
    cut = Cutout2D(h.data.astype(float), T, size * u.arcmin, wcs=WCS(h.header))
    return cut.data, cut.wcs


def fwhm(img, w, c, mags, band):
    x, y = w.world_to_pixel(c)
    _, d2, _ = c.match_to_catalog_sky(c, nthneighbor=2)
    s = (d2.arcsec > 15) & np.isfinite(mags[band]) & (mags[band] > 15) & (mags[band] < 18.5) & \
        (x > 8) & (y > 8) & (x < img.shape[1] - 8) & (y < img.shape[0] - 8) & (c.separation(D.NUC).arcsec > 60)
    out = []
    for xi, yi in zip(x[s], y[s]):
        xi, yi = int(round(float(xi))), int(round(float(yi)))
        sub = img[yi - 6:yi + 7, xi - 6:xi + 7]
        sub = np.clip(sub - np.median(img[yi - 12:yi + 13, xi - 12:xi + 13]), 0, None)
        if sub.sum() <= 0:
            continue
        yy, xx = np.mgrid[-6:7, -6:7]
        cx, cy = (sub * xx).sum() / sub.sum(), (sub * yy).sum() / sub.sum()
        var = (sub * ((xx - cx) ** 2 + (yy - cy) ** 2)).sum() / sub.sum() / 2
        out.append(2.355 * np.sqrt(var))
    return float(np.median(out)), len(out)


def main():
    t, c, g, mags = D.gaia()
    lim = {r["dss"]: r for r in json.loads((HERE / "dss_limits.json").read_text())}
    rng = np.random.default_rng(2)
    res = []
    for band, old, new in PAIRS:
        a, wa = load(old)
        b, wb = load(new)
        b = reproject_interp((b, wb), wa, shape_out=a.shape)[0]
        pix = abs(wa.proj_plane_pixel_scales()[0].to(u.arcsec).value)
        fa, na = fwhm(a, wa, c, mags, band)
        fb, nb = fwhm(b, wa, c, mags, band)
        f0 = max(fa, fb)
        if fa < f0:
            a = gaussian_filter(a, np.sqrt(f0 ** 2 - fa ** 2) / 2.355)
        if fb < f0:
            b = gaussian_filter(b, np.sqrt(f0 ** 2 - fb ** 2) / 2.355)
        ok = np.isfinite(a) & np.isfinite(b)
        sel = ok.copy()
        for _ in range(6):
            k, z = np.polyfit(b[sel], a[sel], 1)
            r = a - (k * b + z)
            sg = 1.4826 * np.median(np.abs(r[sel]))
            sel &= np.abs(r) < 3 * sg
        diff = np.where(ok, a - (k * b + z), 0.0)  # in units of the 1957 plate
        rx, ry = [], []
        while len(rx) < 400:
            p = D.NUC.directional_offset_by(rng.uniform(0, 2 * np.pi) * u.rad, rng.uniform(45, 110) * u.arcsec)
            if p.separation(T).arcsec < 10:
                continue
            px, py = wa.world_to_pixel(p)
            if 12 < px < a.shape[1] - 12 and 12 < py < a.shape[0] - 12:
                rx.append(float(px)); ry.append(float(py))
        fr = D.netflux(diff, np.c_[rx, ry], pix)
        sd = 1.4826 * np.median(np.abs(fr - np.median(fr)))
        tx, ty = wa.world_to_pixel(T)
        ft = float(D.netflux(diff, np.c_[[float(tx)], [float(ty)]], pix)[0]) - float(np.median(fr))
        # calibration of the 1957 plate in the 3" aperture (same as dss_limits): refit here on the cutout
        # region-free full image so the zero point matches; reuse the polynomial by re-deriving it
        full = fits.open(D.CACHE / f"{old}.fits")[0]
        img, w = full.data.astype(float), WCS(full.header)
        x, y = w.world_to_pixel(c)
        _, d2, _ = c.match_to_catalog_sky(c, nthneighbor=2)
        iso = (d2.arcsec > 12) & (c.separation(D.NUC).arcsec > 300) & np.isfinite(mags[band]) & \
              (x > 20) & (y > 20) & (x < img.shape[1] - 20) & (y < img.shape[0] - 20)
        fl = D.netflux(gaussian_filter(img, np.sqrt(max(f0 ** 2 - fa ** 2, 0)) / 2.355), np.c_[x[iso], y[iso]], pix)
        okf = fl > 0
        mi, mc = -2.5 * np.log10(fl[okf]), mags[band][iso][okf]
        s = mc > 16
        for _ in range(6):
            cf = np.polyfit(mi[s], mc[s], 2)
            rr = mc - np.polyval(cf, mi)
            s &= np.abs(rr) < 3 * 1.4826 * np.median(np.abs(rr[s]))
        limm = float(np.polyval(cf, -2.5 * np.log10(abs(ft) + 3 * sd)))
        rec = dict(band=band.upper(), plates=[lim[old]["date"] + " " + lim[old]["survey"],
                                              lim[new]["date"] + " " + lim[new]["survey"]],
                   fwhm_arcsec=[round(fa * pix, 2), round(fb * pix, 2)], n_fwhm_stars=[na, nb],
                   scale=round(float(k), 3), residual_sigma=round(ft / sd, 2),
                   residual_sign="brighter in 1957" if ft > 0 else "brighter in later plate",
                   disk_diff_noise_vs_single_plate=round(float(sd), 2),
                   limit_mag_3sigma=round(limm, 2), limit_absmag=round(limm - D.MU - D.A[band], 2))
        print(rec)
        res.append(rec)
        fits.writeto(HERE / "dss" / f"diff_{band}.fits", diff.astype(np.float32), wa.to_header(), overwrite=True)
    (HERE / "dss_diff.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
