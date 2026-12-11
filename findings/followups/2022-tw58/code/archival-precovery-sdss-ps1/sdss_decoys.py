"""Chance of an unrelated source in the 2007-12-19 search region. The MPC-only orbit predicts the object in a strip
3-sigma long (+-3 x 3.81") and 3-sigma wide (+-3 x hypot(0.10, 0.08)") along PA 113 deg. Count, on the whole r frame
(7243-3-0129) coadded with g and i through the header WCS, matched-filter peaks as bright as the candidate or brighter
(S/N >= 5) and as faint as a few times it (S/N < 40), then (a) the expected number in the strip from the density and
(b) the fraction of 2000 random strips (decoys, same shape and orientation) that hold one. -> sdss_decoys.json"""
import bz2, json, math
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

fr = {b: fits.open(bz2.open(f"sdss/frame-{b}-007243-3-0129.fits.bz2"))[0] for b in "gri"}
wr = WCS(fr["r"].header)
ny, nx = fr["r"].data.shape
yy, xx = np.mgrid[0:ny, 0:nx]
co, wt = 0, 0
for b, h in fr.items():
    w = WCS(h.header)
    if b == "r":
        img = h.data.astype(float)
    else:   # map onto the r grid: offset at the frame centre (same camcol: rotation and scale differ < 1e-4)
        ra, dec = wr.all_pix2world(nx / 2, ny / 2, 0)
        x, y = w.all_world2pix(ra, dec, 0)
        img = ndimage.shift(h.data.astype(float), (ny / 2 - float(y), nx / 2 - float(x)), order=1)
    nz = 1.4826 * np.median(np.abs(img - np.median(img)))
    co = co + img / nz ** 2; wt = wt + 1 / nz ** 2
co = co / wt
k = np.exp(-((np.arange(-6, 7)[:, None]) ** 2 + (np.arange(-6, 7)[None]) ** 2) / (2 * 1.4 ** 2))
mf = ndimage.convolve(co - np.median(co), k / k.sum())
mfn = mf / (1.4826 * np.median(np.abs(mf - np.median(mf))))
pk = (mfn == ndimage.maximum_filter(mfn, 5)) & (mfn >= 5) & (mfn < 40)
py, px = np.nonzero(pk)
m = (px > 20) & (px < nx - 20) & (py > 20) & (py < ny - 20)
px, py = px[m], py[m]
area = (nx - 40) * (ny - 40) * 0.396 ** 2
dens = len(px) / area
L, W = 3 * 3.81, 3 * math.hypot(0.10, 0.08)
strip = 2 * L * 2 * W
# orientation of PA 113 deg on the pixel grid
ra0, dec0 = wr.all_pix2world(nx / 2, ny / 2, 0)
pa = math.radians(113)
x1, y1 = wr.all_world2pix(ra0 + math.sin(pa) / 3600 / math.cos(math.radians(dec0)), dec0 + math.cos(pa) / 3600, 0)
ux, uy = (float(x1) - nx / 2), (float(y1) - ny / 2)
nrm = math.hypot(ux, uy); ux, uy = ux / nrm, uy / nrm
rng = np.random.default_rng(2007)
hits = 0
N = 2000
for _ in range(N):
    cx, cy = rng.uniform(60, nx - 60), rng.uniform(60, ny - 60)
    dx, dy = (px - cx) * 0.396, (py - cy) * 0.396
    al = dx * ux + dy * uy; ac = -dx * uy + dy * ux
    hits += bool(np.any((np.abs(al) <= L) & (np.abs(ac) <= W)))
res = dict(n_peaks=int(len(px)), area_arcsec2=area, density_per_arcsec2=dens, strip_arcsec2=strip,
           expected_in_strip=dens * strip, decoy_fraction=hits / N, n_decoys=N)
json.dump(res, open("sdss_decoys.json", "w"), indent=1)
print(res)
