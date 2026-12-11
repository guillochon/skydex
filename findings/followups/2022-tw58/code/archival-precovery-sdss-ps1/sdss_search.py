"""Search the SDSS g+r+i coadd of each run around the prediction: matched-filter peaks within 20"."""
import bz2, glob, json, math, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from scipy import ndimage
import orbitlib as O
import predict as P

fit = sys.argv[1]
R = 50  # half-size (pix)
for run, fld in (("7243", "0129"), ("7265", "0126")):
    files = {b: glob.glob(f"sdss/frame-{b}-00{run}-3-{fld}.fits.bz2")[0] for b in "gri"}
    hr = fits.open(bz2.open(files["r"]))[0].header
    wr = WCS(hr)
    t = Time(hr["TAI"] / 86400 + 0.0007, format="mjd", scale="tai")
    row = P.run(fit, [t.utc.jd], "645")[0]
    xr, yr = wr.all_world2pix(row["ra"], row["dec"], 0)
    co, wt = 0, 0
    for b, f in files.items():
        with fits.open(bz2.open(f)) as h:
            img = h[0].data.astype(float); w = WCS(h[0].header)
        x, y = w.all_world2pix(row["ra"], row["dec"], 0)
        xi, yi = int(round(float(x))), int(round(float(y)))
        cut = img[yi - R - 2:yi + R + 3, xi - R - 2:xi + R + 3]
        cut = ndimage.shift(cut, (yi - float(y), xi - float(x)), order=1)[2:-2, 2:-2]
        nz = 1.4826 * np.median(np.abs(cut - np.median(cut)))
        co = co + cut / nz ** 2; wt = wt + 1 / nz ** 2
    co = co / wt
    nz = 1.4826 * np.median(np.abs(co - np.median(co)))
    k = np.exp(-((np.arange(-6, 7)[:, None]) ** 2 + (np.arange(-6, 7)[None]) ** 2) / (2 * 1.4 ** 2))
    mf = ndimage.convolve(co - np.median(co), k / k.sum())
    mfn = mf / (1.4826 * np.median(np.abs(mf - np.median(mf))))
    pk = (mfn == ndimage.maximum_filter(mfn, 5)) & (mfn > 3.5)
    yy, xx = np.nonzero(pk)
    pa = math.radians(row["pa"])
    print(f"run {run}: pred {row['ra']:.6f} {row['dec']:.6f} 1sig {row['smaj']:.2f}x{row['smin']:.2f} PA {row['pa']:.0f}")
    for x, y in zip(xx, yy):
        dx, dy = (x - R) * 0.396, (y - R) * 0.396   # pixel offsets (arcsec)
        ra, dec = wr.all_pix2world(float(xr) + x - R, float(yr) + y - R, 0)
        de, dn = O.tangent_offsets(ra, dec, row["ra"], row["dec"])
        along = de * math.sin(pa) + dn * math.cos(pa); across = de * math.cos(pa) - dn * math.sin(pa)
        if math.hypot(de, dn) < 20:
            print(f"   peak S/N {mfn[y, x]:5.1f} at dE {float(de):+6.2f} dN {float(dn):+6.2f}  along {float(along):+6.2f} across {float(across):+6.2f}")
    np.save(f"sdss_coadd_{run}.npy", co)
